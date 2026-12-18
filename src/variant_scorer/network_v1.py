"""Pinned, read-only HF transfer and RefSNP resolution. Standard library only."""
import argparse, csv, gzip, hashlib, json, os, re, socket, subprocess, tempfile, time
from pathlib import Path, PurePosixPath, PureWindowsPath
import stat
from urllib.parse import quote, urlsplit
from urllib.request import Request, build_opener, HTTPRedirectHandler
from urllib.error import HTTPError, URLError

# Default config, cache, audit paths, and NCBI RefSNP endpoint
CFG=Path('configs/audit/stage43d_v1.json')
CACHE=Path('output/cache/mvapred_v0_1_1_dev')
AUDIT=Path('output/audits/stage43d_v1')
NCBI='https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/'
# RefSeq chromosome accession version numbers and mapping to chromosome names
VERSIONS=[11,12,12,12,10,12,14,11,12,11,10,12,11,9,10,10,11,10,10,11,9,11,11,10]
CHROM={f'NC_{i:06d}.{v}':str(i) if i<=22 else 'X' if i==23 else 'Y' for i,v in enumerate(VERSIONS,1)}
MAX_BYTES=1024**3

def req(ok,msg):
    # Fail fast with RuntimeError when a guard condition is not met
    if not ok: raise RuntimeError(msg)

def sha(p):
    # Stream a file in 1 MiB chunks to compute its SHA-256 digest
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024**2),b''):h.update(b)
    return h.hexdigest()

def safe(path):
    raw=os.fspath(path); posix=PurePosixPath(raw); win=PureWindowsPath(raw); p=Path(raw)
    # Reject absolute, drive-relative, rooted, UNC, traversal and device paths
    # on both platforms, including Windows alternate data streams.
    req(bool(raw) and raw not in ('.','..') and not posix.anchor and not win.anchor
        and '..' not in posix.parts and '..' not in win.parts
        and not any(c in raw for c in ('\x00', ':', '<', '>', '|', '?', '*', '"'))
        and not any(PureWindowsPath(x).is_reserved() or x.endswith((' ','.')) for x in win.parts)
        and (os.name=='nt' or '\\' not in raw), 'Unsafe path')
    # Also reject symlinks and reparse points along the path and its parents
    for x in (p,*p.parents):
        req(not x.is_symlink(), 'Unsafe path')
        try: info=x.lstat()
        except FileNotFoundError: continue
        req(not (getattr(info,'st_file_attributes',0) & getattr(stat,'FILE_ATTRIBUTE_REPARSE_POINT',0x400)), 'Unsafe path')
    return p

def write_atomic(p,data):
    # Write to a temp file in the target folder, then atomically replace p
    p=safe(p);p.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(dir=p.parent,prefix='.tmp-',suffix='.part')
    try:
        with os.fdopen(fd,'wb') as f:f.write(data)
        os.replace(tmp,p)
    finally:
        Path(tmp).unlink(missing_ok=True)

def jsonbytes(x):
    # Serialize JSON deterministically as UTF-8 bytes without NaN values
    return (json.dumps(x,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()

class Redirect(HTTPRedirectHandler):
    def redirect_request(self,req0,fp,code,msg,headers,newurl):
        # Allow HTTPS redirects only and strip auth tokens on cross-host hops
        old=urlsplit(req0.full_url);new=urlsplit(newurl)
        req(new.scheme=='https' and new.hostname and new.username is None and new.password is None,'Unsafe redirect')
        out=super().redirect_request(req0,fp,code,msg,headers,newurl)
        if out is not None:
            out.remove_header('Authorization')
            if old.netloc==new.netloc=='huggingface.co' and req0.get_header('Authorization'):
                out.add_unredirected_header('Authorization',req0.get_header('Authorization'))
        return out

def response(url,token=None):
    # Open a guarded HTTPS connection to an allowlisted host
    u=urlsplit(url);req(u.scheme=='https' and u.netloc in ('huggingface.co','api.ncbi.nlm.nih.gov'),'Unexpected endpoint')
    r=Request(url,headers={'User-Agent':'MVaPRed-educational/0.1','Accept-Encoding':'identity'})
    if token:
        req(u.netloc=='huggingface.co','Token cannot go to NCBI');r.add_unredirected_header('Authorization','Bearer '+token)
    try:return build_opener(Redirect()).open(r,timeout=90)
    except HTTPError as e:raise RuntimeError('HTTP '+str(e.code)+' from '+u.netloc) from None
    except (URLError,OSError) as e:raise RuntimeError('Network failure from '+u.netloc+' ('+type(e).__name__+')') from None

def small(url,token=None,limit=32*1024**2):
    # Download a small JSON/text payload up to limit bytes
    with response(url,token) as r:b=r.read(limit+1)
    req(len(b)<=limit,'Response too large');return b

def resolve_record(data,rs):
    # Parse NCBI RefSNP JSON and keep only clean primary GRCh38 SNV alleles
    req(str(data.get('refsnp_id'))==rs,'RefSNP identity mismatch')
    if 'primary_snapshot_data' not in data:
        raise RuntimeError('RefSNP is merged, withdrawn or unsupported; use current rsID')
    keys=set();excluded=0
    for p in data['primary_snapshot_data']['placements_with_allele']:
        seq=p.get('seq_id');c=CHROM.get(seq)
        if c is None:continue
        annot=p.get('placement_annot',{});traits=annot.get('seq_id_traits_by_assembly',[])
        if not any(re.fullmatch(r'GRCh38(?:\.p\d+)?',str(t.get('assembly_name',''))) for t in traits):continue
        if annot.get('is_mismatch') or annot.get('is_aln_opposite_orientation'):continue
        for x in p.get('alleles',[]):
            s=x.get('allele',{}).get('spdi',{});r=s.get('deleted_sequence');a=s.get('inserted_sequence');pos=s.get('position')
            if s.get('seq_id')!=seq or not isinstance(pos,int) or pos<0 or not isinstance(r,str) or not isinstance(a,str) or len(r)!=1 or len(a)!=1 or r not in 'ACGT' or a not in 'ACGT':excluded+=1;continue
            if r!=a:keys.add((c,pos+1,r,a))
    req(keys,'No supported primary GRCh38 nuclear SNV alleles')
    return dict(rsid='rs'+rs,variants=[list(k) for k in sorted(keys,key=lambda k:(int(k[0]) if k[0].isdigit() else 23 if k[0]=='X' else 24,*k[1:]))],unsupported_allele_records=excluded)

def resolve(rs):
    # Fetch and validate an rsID record from NCBI, adding hash and timestamp metadata
    m=re.fullmatch(r'rs([1-9]\d{0,19})',rs,re.I);req(m,'Use rs followed by digits')
    raw=small(NCBI+m[1]);x=resolve_record(json.loads(raw),m[1]);x.update(response_sha256=hashlib.sha256(raw).hexdigest(),resolved_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),assembly='GRCh38');return x

class Remote:
    def __init__(self,config,token=None):
        # Store pinned config, HF token, and cache/download counters
        self.q=config;self.token=token;self.base='https://huggingface.co/datasets/'+config['repository']+'/resolve/'+config['revision']+'/'
        self.manifest_path=safe(CACHE/'manifest.json');self.manifest=None;self.downloaded=0
    def manifest_check(self,fetch=False):
        # Download (if requested) and verify the pinned remote manifest against config
        p=self.manifest_path
        if fetch:
            req(self.token,'Set HF_TOKEN (read permission)');data=small(self.base+'manifest.json',self.token,2*1024**2);req(hashlib.sha256(data).hexdigest()==self.q['manifest_sha256'],'Remote manifest hash mismatch');write_atomic(p,data)
        req(p.is_file() and sha(p)==self.q['manifest_sha256'],'Pinned manifest missing or changed')
        m=json.loads(p.read_text());req(m['repository']==self.q['repository'] and m['version']==self.q['version'] and m['genome']=='GRCh38' and m['mane']=='1.5','Manifest identity')
        for name,x in self.q['files'].items():
            y=m['files'][name];req(x['sha256']==y['sha256'] and x['feature']==y['feature'] and ('bytes' not in x or x['bytes']==y['bytes']) and type(y['bytes']) is int and 0<y['bytes']<=MAX_BYTES,'Manifest entry mismatch '+name)
        self.manifest=m;return m
    def file(self,name,fetch=False):
        # Return a verified cached file or download it atomically within the byte cap
        req(name in self.q['files'] and self.manifest is not None,'File not allowlisted');p=safe(CACHE/'files'/name);entry=self.manifest['files'][name];size=entry['bytes'];h=entry['sha256']
        if p.is_file():
            req(p.stat().st_size==size and sha(p)==h,'Cached file hash mismatch '+name);return p
        req(fetch and self.token,'Cache missing '+name+'; prefetch on transfer node')
        req(self.downloaded+size<=MAX_BYTES,'Per-run download cap 1 GiB; split queries')
        p.parent.mkdir(parents=True,exist_ok=True);fd,tmp=tempfile.mkstemp(dir=p.parent,prefix='.download-',suffix='.part');total=0;digest=hashlib.sha256()
        try:
            with os.fdopen(fd,'wb') as out,response(self.base+quote(name,safe='/'),self.token) as r:
                for b in iter(lambda:r.read(1024**2),b''):
                    total+=len(b);req(total<=size,'Remote file exceeds pinned size');digest.update(b);out.write(b)
            req(total==size and digest.hexdigest()==h,'Remote binary hash mismatch '+name);os.link(tmp,p);self.downloaded+=total
        finally:Path(tmp).unlink(missing_ok=True)
        print('REMOTE SHA256 PASS',name,total,flush=True);return p

def rows(p):
    # Yield tab-delimited rows from a gzipped reference or index table
    with gzip.open(p,'rt',newline='') as f:yield from csv.DictReader(f,delimiter='\t')

def select_names(remote,keys):
    # Pick only the reference tables and score shards needed for the given variants
    names={'references/transcript_reference.tsv.gz','references/exon_cds_topology.tsv.gz'}
    for f in ('ESM1b','GEMME','MutationAssessor_r4','ThermoMPNN'):names.add('scores/'+f+'/index.tsv.gz')
    names.add('scores/DeMaSk_AASM/matrix.npz')
    for n in sorted(names):remote.file(n,True)
    by={}
    for c,p,r,a in keys:by.setdefault(c,set()).add(p)
    proteins=set()
    # Find proteins whose CDS spans any queried coordinate
    for x in rows(remote.file('references/exon_cds_topology.tsv.gz')):
        if x['kind']=='CDS' and any(int(x['start_1based'])<=p<=int(x['end_1based']) for p in by.get(x['chrom'],())):proteins.add(x['refseq_protein'])
    # Collect protein sequence hashes for exact-translation MANE transcripts
    hashes={x['protein_sha256'] for x in rows(remote.file('references/transcript_reference.tsv.gz')) if x['refseq_protein'] in proteins and x['cds_state']=='EXACT_TRANSLATION' and x['exon_state']=='EXON_TOPOLOGY_PASS'}
    # Add matching protein score shards and per-chromosome genomic score files
    for f in ('ESM1b','GEMME','MutationAssessor_r4','ThermoMPNN'):
        for x in rows(remote.file('scores/'+f+'/index.tsv.gz')):
            if x['sequence_sha256'] in hashes:
                req(re.fullmatch(r'scores_\d{5}\.npz',x['shard']),'Shard name');names.add('scores/'+f+'/'+x['shard'])
    for c in by:
        for f in ('GPN_Star','phyloP30way','phastCons30way','phyloP447way','cactus241way'):names.add('scores/'+f+'/chr'+c+'/scores.npz')
    return sorted(names)

def parse_key(s):
    # Parse a variant string like chr2:123:a:g into [chrom, pos, REF, ALT]
    m=re.fullmatch(r'(?:chr)?([1-9]|1\d|2[0-2]|X|Y):([1-9]\d*):([ACGT]):([ACGT])',s,re.I);req(m,'Invalid GRCh38 SNV');c,p,r,a=m.groups();req(r.upper()!=a.upper(),'Equal alleles');return [c.upper(),int(p),r.upper(),a.upper()]

def transfer_guard():
    # Ensure downloads run on an approved ARF transfer node with enough quota
    host=socket.gethostname().split('.')[0];req(host in ('arf-ui4','arf-ui5'),'Use ARF transfer node ui4/ui5')
    from .hpc import resource_guard as g
    print('USER QUOTA',g.live_quota(Path.cwd(),MAX_BYTES+32*1024**2,600),flush=True)
    group=subprocess.check_output(['id','-gn'],text=True,timeout=10).strip();u=g.parse_lfs(subprocess.check_output(['lfs','quota','-g',group,'/arf'],text=True,timeout=15,env={**os.environ,'LC_ALL':'C'}));ds=[x for x in u[1:3] if x];fs=[x for x in u[4:6] if x];req(ds and fs,'Group quota unavailable');print('GROUP QUOTA',g.check_capacity((min(ds),min(fs)),u,MAX_BYTES+32*1024**2,600),flush=True)

def main():
    # Parse CLI arguments and load the pinned audit config
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('mode',choices=['prepare','resolve','prefetch']);ap.add_argument('--rsid',action='append',default=[]);ap.add_argument('--variant',action='append',default=[]);a=ap.parse_args();q=json.loads(safe(CFG).read_text());transfer_guard()
    # Resolve-only mode: query NCBI and cache rsID JSON files
    if a.mode=='resolve':
        req(a.rsid and not a.variant,'Specify --rsid');req(len(a.rsid)<=20,'At most 20 rsIDs per request')
        for r in a.rsid:
            x=resolve(r);write_atomic(CACHE/'rsids'/(x['rsid']+'.json'),jsonbytes(x));print(json.dumps(x),flush=True);time.sleep(.4)
        return
    # Prepare/prefetch modes: require approval, HF token, and selected shard downloads
    req(len(a.rsid)+len(a.variant)<=20,'At most 20 inputs per prefetch');token=os.environ.get('HF_TOKEN','').strip();req(token,'Set HF_TOKEN (read token)');req(input('Read-only HF download, maximum 1 GiB (no push). Type FETCH: ')=='FETCH','Not approved')
    keys=[parse_key(s) for s in a.variant];res=[]
    for r in ([q['rsid']] if a.mode=='prepare' else a.rsid):
        x=resolve(r);res.append(x);keys.extend(x['variants']);write_atomic(CACHE/'rsids'/(x['rsid']+'.json'),jsonbytes(x));print('REFSNP',json.dumps(x),flush=True);time.sleep(.4)
    if a.mode=='prepare':keys.append(q['sample'])
    req(keys and len(keys)<=100,'No variants or too many alleles');keys=[list(k) for k in sorted(set(map(tuple,keys)))];remote=Remote(q,token);remote.manifest_check(True);names=select_names(remote,keys)
    for n in names:remote.file(n,True)
    # Write audit receipt for the prepare workflow
    if a.mode=='prepare':
        req(['11',5227002,'T','A'] in keys,'rs334 expected GRCh38 allele not returned');receipt=dict(status='PREFETCH_PASS',revision=q['revision'],manifest_sha256=q['manifest_sha256'],keys=keys,rsids=res,files={n:remote.manifest['files'][n]['sha256'] for n in names},downloaded_bytes=remote.downloaded);write_atomic(AUDIT/'prefetch.json',jsonbytes(receipt))
    print('PREFETCH PASS',len(names),'verified files;',remote.downloaded,'new bytes',flush=True)

if __name__=='__main__':main()
