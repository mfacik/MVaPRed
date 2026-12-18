"""Local GRCh38 MANE SNV research scoring; frozen source and model policy."""
import argparse, bisect, collections, functools, gzip, json, math, re, socket
from pathlib import Path
import numpy as np

# audit helpers: b = constants and checks (AA, LENS, req, rows, CODE), d = reference loading and variant mapping.
from .audit import stage35b0_v1 as b, stage37d0_v1 as d
from .rasp_lookup_v1 import Lookup, fingerprint, sha
from .ridge_model_v1 import score_one

# Config that pins (by SHA-256) every input file, the model and the catalog
CFG=Path('configs/audit/stage43c_v1.json')

# The 12 model features: 4 protein-level, PROVEAN, DeMaSk, GPN-Star, 4 conservation tracks, RaSP
FEATURES=('ESM1b','GEMME','MutationAssessor_r4','ThermoMPNN','PROVEAN','DeMaSk_AASM','GPN_Star','phyloP30way','phastCons30way','phyloP447way','cactus241way','RaSP')
AA=b.AA; DNA='ACGT'; req=b.req
# Number of loaded .npz score files kept in memory (see Engine.__init__)
CACHE_SIZE=16

# Parse "chr:pos:REF:ALT" (GRCh38 SNV, 1-based) into a tuple; raise ValueError if invalid
def parse_variant(s):
    m=re.fullmatch(r'(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y):([1-9][0-9]*):([ACGT]):([ACGT])',s,re.I)
    if not m:raise ValueError('Use chr:position:REF:ALT, GRCh38 SNV, 1-based')
    c,p,r,a=m.groups();c=c.upper();p=int(p);r=r.upper();a=a.upper()
    if p>b.LENS[c] or r==a:raise ValueError('Invalid position or equal alleles')
    return c,p,r,a

# Reading a VCF file. It checks its header and yield one "chr:pos:REF:ALT" string per ALT allele.
def vcf_keys(path):
    path=Path(path); header=False; version=False
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:

        for line in f:
            if line.startswith('##fileformat=VCFv'):version=True
            # Reject files built on an older genome assembly.
            if line.startswith('##reference=') and ('GRCh37' in line or 'hg19' in line):raise ValueError('VCF declares GRCh37/hg19')
            if line.startswith('#CHROM\tPOS\tID\tREF\tALT\t'):header=True
            if line.startswith('#'):continue
            if not (version and header):raise ValueError('Missing VCF header')
            cols=line.rstrip('\r\n').split('\t');req(len(cols)>=8,'Invalid VCF record')
            for alt in cols[4].split(','):
                raw=':'.join([cols[0],cols[1],cols[3],alt]);yield raw
    req(version and header,'Missing VCF header')

# Combining native-score candidates: One agreed value is used, several different values are HOLD and none values are MISSING.
def unique_native(items):
    vals={x['score'] for x in items};req(all(math.isfinite(x) for x in vals),'Nonfinite native value')
    return dict(score=next(iter(vals)) if len(vals)==1 else None,status='FINITE_NATIVE_CANDIDATE' if len(vals)==1 else 'MULTIPLE_NATIVE_VALUES_HOLD' if vals else 'MISSING',candidates=items)

# Index of coding segments per chromosome, that way it can be quickly determined which transcripts cover a position.
class Intervals:
    def __init__(self,refs):
        groups=collections.defaultdict(list)
        for prot,r in refs.items():
            for seg in r['segments']:groups[r['chrom']].append((seg[0],seg[1],prot,seg))
        self.data={}

        for c,rows in groups.items():
            # sort by start and keep a running maximum of end positions for the search below.
            rows.sort();starts=[];maxends=[];mx=0

            for lo,hi,*_ in rows:starts.append(lo);mx=max(mx,hi);maxends.append(mx)
            self.data[c]=(starts,maxends,rows)

    # Return all (protein, segment) pairs whose segment contains position p on chromosome c
    def find(self,c,p):
        starts,ends,rows=self.data.get(c,([],[],[]));i=bisect.bisect_right(starts,p)-1;out=[]

        while i>=0 and ends[i]>=p:
            lo,hi,prot,seg=rows[i]
            if hi>=p:out.append((prot,seg))
            i-=1
        return sorted(out)

# Checking path safety. It must be a relative path to a real file, with no ".." and no symlinks.
def safe(n):
    p=Path(n);req(not p.is_absolute() and '..' not in p.parts and p.is_file() and not any(x.is_symlink() for x in (p,*p.parents)),'Missing/unsafe '+str(p));return p

# Checking that a file's SHA-256 matches the expected hash h.
def pin(path,h):
    p=safe(path);req(sha(p)==h,'Input hash mismatch '+str(p));return p

# Load the config and verify all pinned files, the RaSP report, the feature lists and the model scope
def metadata():
    q=json.loads(safe(CFG).read_text());iq=json.loads(pin(q['index_config']['path'],q['index_config']['sha256']).read_text())

    for n,h in q['dependencies'].items():pin(n,h)
    for n in ('model','catalog','report','samples'):
        pin(q[n]['path'],q[n]['sha256'])

    # RaSP gate: report must have the expected status, no errors or drift, 16 sample matches, and a matching catalog hash
    r=json.loads(safe(q['report']['path']).read_text());req(r['status']=='RASP_LOOKUP_CATALOG_REVIEW_REQUIRED' and not r['error'] and not r['replay_drift'] and r['results']['sample_matches']==16 and r['output_sha256']['rasp_catalog.json.gz']==q['catalog']['sha256'],'RaSP gate')

    # index features must equal FEATURES without the last one (RaSP).
    req(tuple(iq['features'])==FEATURES[:-1],'Index feature drift')

    # model must use these exact features, 7280 training rows, and be marked research-only
    m=json.loads(safe(q['model']['path']).read_text());req(tuple(m['features'])==FEATURES and m['training_rows']==7280 and m['research_only'] is True,'Model scope drift')
    safe(q['archive']);return q,iq,m


# This holds everything needed to score a variant including references, score indexes and RaSP lookup of the model.
class Engine:
    def __init__(self):

        # Verifying config and model, collecting file hash pins, and set up a cache for score files.
        # One missense variant opens 11 .npz files (5 genomic tracks, PROVEAN, DeMaSk, 4 protein shards),
        # so the cache must hold more than 11 entries or every variant reloads every file.
        self.q,self.iq,self.model=metadata();self.seen={};self.pins={**self.iq['pins'],**{n:x['sha256'] for n,x in self.iq['files'].items()}};self.load=functools.lru_cache(maxsize=CACHE_SIZE)(self._load)

        # Loading MANE transcript references with expected counts and building the position index.
        self.refs=d.load_refs({'expected':{'MANE Select':19167,'MANE Plus Clinical':74},'expected_holds':126},{k:self.verified(n) for k,n in self.iq['ref'].items()});self.intervals=Intervals(self.refs)
        self.protein={};self.roots={k:Path(v['root']) for k,v in self.iq['jobs'].items()}

        # Index the score shards for the four protein-level features using each protein's sequence hash.
        for f in FEATURES[:4]:
            idx=collections.defaultdict(list)
            for x in b.rows(self.verified(self.roots['protein']/f/'index.tsv.gz'),('sequence_sha256','length','native_key_json','shard','row_offset','finite_non_wt')):
                req(re.fullmatch(r'scores_\d{5}\.npz',x['shard']),'Bad shard');idx[x['sequence_sha256']].append(x)
            self.protein[f]=idx
        self.rasp=Lookup(safe(self.q['catalog']['path']),safe(self.q['archive']),self.q['catalog']['sha256'])

    # Release resources. It is used by the "with" block in main().
    def close(self):self.rasp.close();self.load.cache_clear()
    def __enter__(self):return self
    def __exit__(self,*exc):self.close()

    # Return a safe path to a pinned file; check its hash once and detect later changes via its fingerprint
    def verified(self,n):
        n=Path(n).as_posix();p=safe(n);fp=fingerprint(p)
        if n in self.seen:req(fp==self.seen[n],'Source changed '+n)
        else:
            req(n in self.pins,'Unpinned file '+n);pin(n,self.pins[n]);req(fingerprint(p)==fp,'Source changed during hash '+n);self.seen[n]=fp
        return p

    # Loading an .npz score file. It is verified before and after reading.
    def _load(self,n):
        p=self.verified(n)
        with np.load(p,allow_pickle=False) as z:out={k:z[k] for k in z.files}
        self.verified(n);return out

    def arrays(self,n):
        self.verified(n);return self.load(Path(n).as_posix())

    # protein level score for feature f includes residue position i, substituted to amino acid alt.
    def protein_score(self,f,r,i,alt):
        items=[]

        for x in self.protein[f].get(r['protein_sha256'],[]):
            n=int(x['length']);off=int(x['row_offset']);req(n==int(r['protein_length']) and off>=0 and i<n,'Protein shard offset')
            a=self.arrays(self.roots['protein']/f/x['shard'])['scores'];req(a.ndim==2 and a.shape[1]==20 and off+n<=len(a),'Protein array schema')
            v=float(a[off+i,AA.index(alt)]);req(not math.isinf(v),'Infinite native score')
            if math.isfinite(v):items.append(dict(native=json.loads(x['native_key_json']),score=v))
        return unique_native(items)

    # Genomic-level score (GPN-Star and the conservation tracks) for variant k, after checking REF and eligibility.
    def genomic(self,f,k):
        c,p,r,a=k;z=self.arrays(self.roots['genomic']/f/('chr'+c)/'scores.npz');pos=z['positions_0based'];i=int(np.searchsorted(pos,p-1));j=DNA.index(a)
        req(i<len(pos) and pos[i]==p-1 and z['ref_index'][i]==DNA.index(r),'Genomic index REF mismatch')
        bit=i*4+j;req((int(z['eligible_packbits'][bit//8])>>(7-bit%8))&1,'Genomic index not eligible')
        s=z['scores'];v=float(s[i,j] if f=='GPN_Star' else s[i]);req(not math.isinf(v),'Infinite genomic score')
        return dict(score=v if math.isfinite(v) else None,status='FINITE_CANDIDATE' if math.isfinite(v) else 'MISSING')

    # PROVEAN score for a CDS offset and alt base; checks transcript identity and returns a status code.
    def provean(self,r,offset,alt):
        z=self.arrays(self.roots['provean']/('chr'+r['chrom'])/'scores.npz');keys=z['refseq_protein'];i=int(np.searchsorted(keys,r['refseq_protein']));req(i<len(keys) and keys[i]==r['refseq_protein'],'PROVEAN protein identity')

        for f in ('refseq_transcript','cds_sha256','protein_sha256'):req(z[f][i]==r[f],'PROVEAN '+f+' mismatch')
        o=z['row_offsets'];req(0<=offset<int(o[i+1]-o[i]),'PROVEAN offset');j=int(o[i])+offset;l=DNA.index(alt);state=int(z['states'][j,l]);v=float(z['scores'][j,l]);req(state in (0,1,2,3) and math.isfinite(v)==(state in (1,2)) and not math.isinf(v),'PROVEAN state')
        return dict(score=v if state in (1,2) else None,status={0:'MISSING',1:'UNVERSIONED_CANDIDATE',2:'VERSIONED_CANDIDATE',3:'CONFLICT_HOLD'}[state])

    # Score one variant k = (chrom, pos, REF, ALT): map it to every overlapping transcript, then score missense effects
    def query(self,k):
        contexts=[];c,p,ref,alt=k

        for prot,seg in self.intervals.find(c,p):
            r=self.refs[prot]

            # A REF mismatch is a query-level HOLD, not a missing score.
            # CDS offset of the position inside the segment. The direction depends on strand.
            i=seg[2]+(p-seg[0] if r['strand']=='+' else seg[1]-p)
            if r['cds_sequence'][i]!=d.orient(r,ref):return dict(query=list(k),status='HOLD_REF_MISMATCH',contexts=[])
            # map the variant to exon, codons, amino acid change and consequence.
            i,en,rc,ac,ch,kind,inv=d.map_one(r,seg,k)
            row={f:r[f] for f in ('role','gene','gene_id','hgnc','refseq_protein','refseq_transcript','ensembl_protein','ensembl_transcript','strand','protein_sha256','cds_sha256')};row.update(exon=en,cds_offset_0based=i,wt_codon=rc,alt_codon=ac,change=ch,consequence=kind)

            if kind=='missense':
                scores={f:self.protein_score(f,r,i//3,ch[-1]) for f in FEATURES[:4]};scores['PROVEAN']=self.provean(r,i,alt)
                matrix=self.arrays(self.roots['protein']/'DeMaSk_AASM/matrix.npz')['scores'];req(matrix.shape==(20,20),'DeMaSk shape');scores['DeMaSk_AASM']=dict(score=float(matrix[AA.index(ch[0]),AA.index(ch[-1])]),status='FINITE_CANDIDATE')
                scores.update({f:self.genomic(f,k) for f in FEATURES[6:11]});seq=''.join(b.CODE[r['cds_sequence'][j:j+3]] for j in range(0,int(r['protein_length'])*3,3));scores['RaSP']=self.rasp.query(prot,seq,ch)
                result=score_one(self.model,{f:v['score'] for f,v in scores.items()});row.update(scores=scores,model=result)
            contexts.append(row)
        return dict(query=list(k),status='MISSENSE_CONTEXTS' if any(x['consequence']=='missense' for x in contexts) else 'NO_MISSENSE_IN_VALIDATED_MANE' if contexts else 'OUTSIDE_VALIDATED_MANE_CDS',contexts=contexts)

# Command-line entry: read variants (--variant or --vcf), score each one, print one JSON line per variant
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--assembly',required=True,choices=['GRCh38']);g=ap.add_mutually_exclusive_group(required=True);g.add_argument('--variant',action='append');g.add_argument('--vcf');args=ap.parse_args()
    from .hpc import resource_guard
    # on a recognized cluster host, apply the resource guard.
    if resource_guard.host_kind(socket.gethostname().split(".")[0]) != "unknown":resource_guard.allocation(1,4096)
    raw=args.variant if args.variant else vcf_keys(args.vcf)

    with Engine() as e:
        for n,s in enumerate(raw,1):
            req(n<=1000,'Batch limit 1000 alleles; split file')
            # malformed input is reported as a JSON line and skipped, not a crash.
            try:k=parse_variant(s)
            except ValueError as ex:print(json.dumps(dict(input=s,status='UNSUPPORTED_INPUT',reason=str(ex))),flush=True);continue
            print(json.dumps(e.query(k),allow_nan=False,separators=(',',':')),flush=True)
if __name__=='__main__':main()
