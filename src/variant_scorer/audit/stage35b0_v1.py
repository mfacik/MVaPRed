"""35B-R0: independent CDS reconstruction, existing score evidence gate only."""
import argparse, collections as C, csv, gzip, hashlib, json, os, re,  subprocess, time
from decimal import Decimal
from pathlib import Path
BASE=Path('output/audits/stage35b0_v1'); CFG=Path('configs/audit/stage35b0_v1.json')
KEY=('chrom','pos_1based','ref','alt'); AA='ACDEFGHIKLMNPQRSTVWY'
CHROMS=[str(i) for i in range(1,23)]+['X','Y']
LENS=dict(zip(CHROMS,[248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468,156040895,57227415]))
CODE=dict(zip((a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
COMP=str.maketrans('ACGT','TGCA'); BC=bytes.maketrans(b'ACGT',b'TGCA')
FLAGS=dict(dataset_build=False,training=False,benchmark=False,panel_modified=False,score_transfer=False,production_score_transfer=False,exclusions_created=False,certified_independent=0)
CONTEXT={'ESM1b':'HOLD_REMOTE_RELEASE_AND_ISOFORM_EQUIVALENCE','GEMME':'HOLD_ORIGINAL_MSA_AND_REMOTE_CONFIGURATION','MutationAssessor_r4':'HOLD_MSA_CONTENT_AND_R4_EQUIVALENCE','ThermoMPNN':'HOLD_ORIGINAL_STRUCTURE_AND_CHECKPOINT_EQUIVALENCE','PROVEAN':'HOLD_HISTORICAL_RELEASE_AND_DATABASE_EQUIVALENCE'}
def req(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for x in iter(lambda:f.read(4*1024**2),b''):h.update(x)
    return h.hexdigest()
def readj(p):return json.loads(p.read_text())
def verify(p,h):req(sha(p)==h,'Checksum mismatch '+str(p))
def rows(p,cols):
    with (gzip.open(p,'rt',encoding='utf-8-sig',newline='') if p.suffix=='.gz' else p.open('rt',encoding='utf-8-sig',newline='')) as f:
        r=csv.DictReader(f,delimiter='\t');req(r.fieldnames and len(set(r.fieldnames))==len(r.fieldnames) and set(cols)<=set(r.fieldnames),'Schema '+str(p))
        for x in r:
            req(None not in x and None not in x.values(),'Ragged row '+str(p));yield x
def key(r):
    k=(r['chrom'].removeprefix('chr'),int(r['pos_1based']),r['ref'],r['alt']);req(k[0] in CHROMS and k[1]>0 and k[2] in ('A','C','G','T') and k[3] in ('A','C','G','T') and k[2]!=k[3],'Bad genomic key');return k
def ck(r):return (r['feature'],key(r))
def same(a,b):
    a,b=Decimal(a),Decimal(b);return a.is_finite() and b.is_finite() and a==b
def config():
    q=readj(CFG);p={}
    for tag,x in q['inputs'].items():
        f=Path(x['path']);req(not f.is_absolute() and '..' not in f.parts and f.is_file() and not any(v.is_symlink() for v in (f,*f.parents)),'Missing/unsafe '+str(f));p[tag]=f
        if tag not in ('genome','master','compact','mane_cds_index','current_codon_review'):verify(f,x['sha256'])
    for tag,job,st in [('r3_report','7188939','INDEPENDENT_NUMERIC_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED'),('f_report','7191218','EXPOSURE_POLICY_REVIEW_REQUIRED'),('old_report','7187989','STAGE3435_COMPLETE_LOCAL_PROPOSALS_NOT_APPROVED')]:
        r=readj(p[tag]);req(str(r['job_id'])==job and r['status']==st and not r['error'] and all(not r.get(k,False) for k in FLAGS),'Prior gate '+tag)
    return q,p
def preflight():
    q,p=config()
    from ..hpc import resource_guard as g
    g.live_quota(Path.cwd(),2*1024**3,100)
    group=subprocess.check_output(['id','-gn'],text=True,timeout=10).strip();raw=subprocess.check_output(['lfs','quota','-g',group,'/arf'],text=True,timeout=15,env={**os.environ,'LC_ALL':'C'});u=g.parse_lfs(raw);ds=[v for v in u[1:3] if v];fs=[v for v in u[4:6] if v];req(ds and fs,'Group quota unavailable');g.check_capacity((min(ds),min(fs)),u,2*1024**3,100)
    pol=g.read_json(Path('configs/verified_hpc_limits.json'));req(pol.get('confirmed') is True and pol.get('user')==g.current_user() and pol.get('source') and pol.get('confirmed_utc') and g.positive_int(pol.get('max_concurrent_cpus'),'cpus')>=1 and g.positive_int(pol.get('max_job_cpu_minutes'),'minutes')>=30,'Unconfirmed budget')
    print('35B0 PREFLIGHT PASS | offline; no API, inference or score acceptance',flush=True)
    return q,p
def evidence(q,p):
    cells={};links=C.defaultdict(list);props={};holds={}
    for r in rows(p['r3_cell_review'],(*KEY,'feature','mane_protein','change','role','state','link_states')):
        k=ck(r);req(k not in cells and k[0] in CONTEXT and r['state'] in ('NUMERIC_PASS_CONTEXT_REVIEW','NUMERIC_PASS_IDENTITY_HOLD') and set(json.loads(r['link_states']))=={'DECIMAL_EXACT'},'Cell gate');cells[k]=r
    for r in rows(p['r3_independent_raw_links'],(*KEY,'feature','mane_protein','change','role','expected','independent_value','independent_state','source_id','source_member','source_context')):
        k=ck(r);req(k in cells and r['independent_state']=='DECIMAL_EXACT' and same(r['expected'],r['independent_value']) and all(r[x]==cells[k][x] for x in ('mane_protein','change','role')),'Link mismatch');links[k].append(r)
    for r in rows(p['r3_proposal_numeric_evidence'],(*KEY,'feature','mane_protein','change','value','context','state')):
        k=ck(r);req(k not in props and k in cells and cells[k]['role']=='PRIOR_PROPOSAL' and r['state']=='NUMERICALLY_CORROBORATED_NOT_APPROVED' and all(r[x]==cells[k][x] for x in ('mane_protein','change')) and all(same(r['value'],x['independent_value']) for x in links[k]),'Proposal mismatch');props[k]=r
    for r in readj(p['r3_identity_target_evidence']):
        x=r['genomic_key'];k=(r['feature'],(str(x[0]),int(x[1]),x[2],x[3]));req(k not in holds and k in cells and r['target_protein']==cells[k]['mane_protein'],'Identity evidence mismatch');holds[k]=r
    req(len(cells)==q['expected_cells'] and sum(map(len,links.values()))==q['expected_links'] and set(cells)==set(links) and set(props)=={k for k,r in cells.items() if r['role']=='PRIOR_PROPOSAL'} and len(props)==q['expected_proposals'] and len(holds)==q['expected_holds'] and set(holds)=={k for k,r in cells.items() if r['state']=='NUMERIC_PASS_IDENTITY_HOLD'},'Evidence denominator')
    req(all(len(links[k])==len(json.loads(r['link_states'])) for k,r in cells.items()),'Link multiplicity mismatch')
    req(C.Counter(r['role'] for r in cells.values())=={'PRIOR_PROPOSAL':258,'PRIOR_EXISTING_REPRODUCTION':85,'POSITIVE_CONTROL':160},'Role counts')
    return cells,links,props,holds

def reconstruct(g,segments,strand):
    req(strand in ('+','-') and segments,'Missing CDS');n=0;last=None;parts=[]
    for lo,hi,offset in segments:
        req(all(type(v)==int for v in (lo,hi,offset)) and 1<=lo<=hi<=len(g) and offset==n,'CDS segment bounds/offset')
        req(last is None or (last[1]<lo if strand=='+' else hi<last[0]),'CDS order/overlap');last=(lo,hi)
        x=g[lo-1:hi];parts.append(x if strand=='+' else x.translate(BC)[::-1]);n+=hi-lo+1
    s=b''.join(parts).decode('ascii');req(len(s)%3==0 and set(s)<=set('ACGT'),'Noncanonical CDS');return s

def effect(g,cds,segments,strand,k):
    pos,ref,alt=k[1:];req(1<=pos<=len(g) and g[pos-1:pos]==ref.encode(),'GRCh38 REF mismatch')
    hits=[start+(pos-lo if strand=='+' else hi-pos) for lo,hi,start in segments if lo<=pos<=hi];req(len(hits)==1,'CDS overlap mismatch');i=hits[0]
    r,a=(ref,alt) if strand=='+' else (ref.translate(COMP),alt.translate(COMP));req(cds[i]==r,'Coding REF mismatch')
    j=i-i%3;old=cds[j:j+3];new=old[:i%3]+a+old[i%3+1:];return CODE[old]+str(i//3+1)+CODE[new],old,new,i+1

def genome(p):
    with gzip.open(p,'rb') as f:
        h=None;g=bytearray()
        for line in f:
            if line.startswith(b'>'):
                if h is not None:yield h,g
                h=line[1:].decode('ascii').strip();g=bytearray()
            else:
                req(h is not None,'FASTA header absent');g.extend(line.strip().upper())
        if h is not None:yield h,g

def review(q,p,out):
    cells,links,props,holds=evidence(q,p);wanted={k[1] for k in cells};prot={r['mane_protein'] for r in cells.values()};base={};master={};idx={};prior={};n=0
    for r in rows(p['compact'],(*KEY,'mane_protein','change',*CONTEXT)):
        n+=1;k=(r['chrom'].removeprefix('chr'),int(r['pos_1based']),r['ref'],r['alt'])
        if k in wanted:req(k not in base,'Compact duplicate');base[k]=r
    req(n==q['expected_baseline'] and set(base)==wanted,'Compact denominator')
    for k,r in cells.items():
        x=base[k[1]];req(all(x[v]==r[v] for v in ('mane_protein','change')),'Compact biological key drift');req(x[k[0]]=='' if k in props else all(same(x[k[0]],l['expected']) for l in links[k]),'Compact score drift')
    n=0
    for r in rows(p['master'],('refseq_protein','refseq_transcript','gene','sequence','sha256','length')):
        n+=1;a=r['refseq_protein']
        if a in prot:
            req(a not in master and len(r['sequence'])==int(r['length']) and hashlib.sha256(r['sequence'].encode()).hexdigest()==r['sha256'],'Master digest');master[a]=r
    req(n==q['expected_master'] and set(master)==prot,'Master denominator')
    for r in rows(p['mane_cds_index'],('chrom','mane_protein','transcript','strand','cds_status','cds_sha256','segments_json')):
        a=r['mane_protein']
        if a in prot:req(a not in idx and r['transcript']==master[a]['refseq_transcript'],'CDS transcript mismatch');idx[a]=r
    req(set(idx)==prot,'CDS index coverage')
    for r in rows(p['current_codon_review'],(*KEY,'mane_protein','change','state','observed_protein','observed_change','ref_codon','alt_codon','cds_offset_1based','overlapping_mane_cds')):
        k=(r['chrom'].removeprefix('chr'),int(r['pos_1based']),r['ref'],r['alt'])
        if k in wanted:req(k not in prior,'Prior codon duplicate');prior[k]=r
    req(set(prior)==wanted,'Prior codon coverage')
    by=C.defaultdict(list)
    for k in wanted:by[k[0]].append(k)
    seqby=C.defaultdict(list)
    for a,r in idx.items():seqby[r['chrom'].removeprefix('chr')].append(a)
    results={};seen=set();recon={}
    for h,g in genome(p['genome']):
        chrom=h.split()[0].removeprefix('chr')
        if chrom not in LENS:continue
        req(chrom not in seen and len(g)==LENS[chrom] and 'GRCh38' in h,'Genome primary mismatch '+h);seen.add(chrom)
        for a in seqby[chrom]:
            x=idx[a]
            if x['cds_status']!='EXACT_TRANSLATION':recon[a]=None;continue
            seg=json.loads(x['segments_json']);s=reconstruct(g,seg,x['strand']);translated=''.join(CODE[s[i:i+3]] for i in range(0,len(s),3))
            req(translated.removesuffix('*')==master[a]['sequence'] and hashlib.sha256(s.encode()).hexdigest()==x['cds_sha256'],'Independent CDS translation/digest mismatch '+a);recon[a]=(s,seg,x['strand'])
        for k in by[chrom]:
            x=base[k];a=x['mane_protein'];old=prior[k];req((old['mane_protein'],old['change'])==(a,x['change']),'Prior codon identity drift')
            if old['state']!='EXACT_MANe_CODON' or idx[a]['chrom'].removeprefix('chr')!=chrom or not isinstance(recon.get(a),tuple):results[k]=('HOLD_PRIOR_CODON_OR_CDS','','','','');continue
            s,seg,strand=recon[a];ch,rc,ac,offset=effect(g,s,seg,strand,k)
            req(ch==x['change']==old['observed_change'] and a==old['observed_protein'] and rc==old['ref_codon'] and ac==old['alt_codon'] and offset==int(old['cds_offset_1based']) and old['overlapping_mane_cds']=='1','Independent codon disagreement '+str(k));results[k]=('CODON_AND_CDS_REPLAY_PASS',strand,rc,ac,str(offset))
        for a in seqby[chrom]:
            if recon.get(a):recon[a]=True
        if by[chrom]:print('GRCh38',chrom,'targets',len(by[chrom]),flush=True)
    req(seen==set(CHROMS) and set(results)==wanted,'Genome coverage')
    count=C.Counter();refcounts=C.Counter();proposal_counts=C.Counter()
    with (out/'cell_biological_gate.tsv').open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(('feature',*KEY,'mane_protein','change','role','source_links','numeric_state','reference_state','strand','ref_codon','alt_codon','cds_offset_1based','prior_identity_state','context_gate','disposition'))
        for (feature,k),r in sorted(cells.items()):
            ref=results[k];ident=holds.get((feature,k),{}).get('local_identity_state','NO_PRIOR_IDENTITY_HOLD');state='HOLD_IDENTITY' if (feature,k) in holds else 'HOLD_REFERENCE' if ref[0]!='CODON_AND_CDS_REPLAY_PASS' else CONTEXT[feature]
            w.writerow((feature,*k,r['mane_protein'],r['change'],r['role'],len(links[feature,k]),'DECIMAL_EXACT',*ref,ident,CONTEXT[feature],state));count[feature,state]+=1;refcounts[ref[0]]+=1
            if (feature,k) in props:proposal_counts[feature,state]+=1
    # Local only: no external API readiness assumption, no payload or network requests.
    gates={'remote_pilot':'HOLD_NO_RELEASE_EQUIVALENCE_APPROVAL','prior_identity_holds':len(holds),'per_feature':CONTEXT,'exposure_gates':readj(p['f_remaining_gates']),'production_accepted':0,'next':'Review reference results; separately resolve exact source context and request approval before any remote calls.'}
    (out/'remaining_gates.json').write_text(json.dumps(gates,indent=2,sort_keys=True)+'\n')
    return dict(cells=len(cells),links=sum(map(len,links.values())),proposals=len(props),unique_alleles=len(wanted),target_proteins=len(prot),cds_reconstructed=sum(v is True for v in recon.values()),prior_identity_holds=len(holds),reference_states=dict(refcounts),feature_dispositions={f+'|'+s:n for (f,s),n in count.items()},proposal_dispositions={f+'|'+s:n for (f,s),n in proposal_counts.items()},remote_requests=0,production_accepted=0)

def audit():
    import resource  # Unix-only TRUBA accounting; not needed for inference.
    from ..hpc import resource_guard as g
    req(os.environ.get('STAGE35B0_APPROVED')=='YES','Approval required');alloc=g.allocation(1,2048);policy=g.verified_compute_policy(Path.cwd(),1,30)
    raw=subprocess.check_output(['scontrol','show','job','-o',alloc['job_id']],text=True,timeout=15);fields=dict(re.findall(r'(?:^|\s)([A-Za-z][A-Za-z0-9/]+)=([^\s]+)',raw));m=re.fullmatch(r'(?:(\d+)-)?(\d+):(\d+):(\d+)',fields.get('TimeLimit',''));req(fields.get('Partition')=='debug' and fields.get('Account')==g.current_user() and 'gpu' not in (fields.get('AllocTRES','')+fields.get('ReqTRES','')).lower() and m and int(m[1] or 0)*86400+int(m[2])*3600+int(m[3])*60+int(m[4])<=1800 and fields.get('NumCPUs')=='1' and alloc['allocated_cpus']==1 and policy['observed_active_cpus']==1 and 2048<=alloc['allocated_mem_mib']<=2170,'Allocation mismatch')
    out=BASE/('result_'+alloc['job_id']);out.mkdir(parents=True,exist_ok=False);start=time.monotonic();cpu=time.process_time();stage='PREFLIGHT';err='';res={};rc=0
    try:
        q,p=preflight();stage='INPUT_HASHES'
        for tag,x in q['inputs'].items():verify(p[tag],x['sha256']);print('SHA PASS',tag,flush=True)
        stage='BIOLOGICAL_REPLAY';res=review(q,p,out);stage='DONE'
    except Exception as ex:err=repr(ex);rc=1;print('HOLD',stage,err,flush=True)
    report=dict(stage='35B0_v1',job_id=alloc['job_id'],status='BIOLOGICAL_REFERENCE_REVIEW_REQUIRED' if not rc else 'FAILED_INCOMPLETE_35B0',failed_stage=stage if rc else None,error=err,allocation=dict(alloc,policy=policy),elapsed_seconds=round(time.monotonic()-start,3),cpu_seconds=round(time.process_time()-cpu,3),max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,script_sha256=sha(Path(__file__)),config_sha256=sha(CFG),output_sha256={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file()},results=res,**FLAGS,limitations=['Independent CDS reconstruction uses pinned previously validated segments; not independent GFF annotation.','Numeric evidence reused; no remote version equivalence, source MSA or coordinate certification.','All previous identity holds preserved; no production acceptance or dataset/exclusion.'])
    (out/'report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print('REPORT',out/'report.json',report['status'],flush=True);return rc
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['preflight','audit']);a=parser.parse_args()
    if a.mode=='preflight':preflight()
    else:raise SystemExit(audit())
