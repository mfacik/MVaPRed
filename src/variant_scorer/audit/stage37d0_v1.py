"""37D0: all eligible overlapping MANE CDS contexts and reversible single-SNV routes; no score transfer."""
import argparse,bisect,collections as C,csv,gzip,hashlib,json,os,re, subprocess,time
from pathlib import Path
from . import stage35b0_v1 as b
BASE=Path('output/audits/stage37d0_v1'); CFG=Path('configs/audit/stage37d0_v1.json'); MINUTES=30
req=b.req;sha=b.sha
REF=('role','chrom','gene','gene_id','hgnc','refseq_transcript','ensembl_transcript','refseq_protein','ensembl_protein','protein_length','protein_sha256','strand','cds_state','cds_sha256','cds_sequence','exon_state')
TOP=('role','refseq_transcript','refseq_protein','chrom','strand','kind','ordinal_transcript_order','start_1based','end_1based','exon_number','phase','cds_offset_0based')
COLS=(*b.KEY,'role','gene','gene_id','hgnc','refseq_transcript','ensembl_transcript','refseq_protein','ensembl_protein','protein_sha256','strand','exon_number','cds_offset_1based','ref_codon','alt_codon','change','consequence','first_codon','assigned_context','inverse_snv_keys_json')
def digest(s):return hashlib.sha256(s.encode('ascii')).hexdigest()
def writej(p,obj):
    with p.open('x') as f:json.dump(obj,f,indent=2,sort_keys=True);f.write('\n')
def config():
    q=b.readj(CFG);p={}
    req(q['wall_minutes']==MINUTES,'Walltime pin')
    for tag,x in q['inputs'].items():
        f=Path(x['path']);req(not f.is_absolute() and '..' not in f.parts and f.is_file() and not any(v.is_symlink() for v in (f,*f.parents)),'Missing/unsafe '+str(f));p[tag]=f
        if tag in ('prior_report','guard','helper'):b.verify(f,x['sha256'])
    r=b.readj(p['prior_report']);req(r['job_id']=='7191581' and r['status']=='REFERENCE_AND_CODING_OPPORTUNITIES_REVIEW_REQUIRED' and not r['error'] and all(not r.get(k,False) for k in b.FLAGS),'Prior gate')
    req(r['results']['reference']['eligible']==q['expected'] and r['results']['reference']['prior_drifts']==0 and r['results']['baseline']['states']=={'EXACT_EXPECTED_CHANGE':q['expected_baseline']},'Prior denominator')
    for tag in ('ref','top','baseline'):req(r['output_sha256'][p[tag].name]==q['inputs'][tag]['sha256'],'Output pin drift')
    return q,p

def preflight():
    q,p=config();from ..hpc import resource_guard as g
    g.live_quota(Path.cwd(),2*1024**3,100)
    group=subprocess.check_output(['id','-gn'],text=True,timeout=10).strip();u=g.parse_lfs(subprocess.check_output(['lfs','quota','-g',group,'/arf'],text=True,timeout=15,env={**os.environ,'LC_ALL':'C'}));ds=[x for x in u[1:3] if x];fs=[x for x in u[4:6] if x];req(ds and fs,'Group quota unavailable');g.check_capacity((min(ds),min(fs)),u,2*1024**3,100)
    pol=g.read_json(Path('configs/verified_hpc_limits.json'));req(pol.get('confirmed') is True and pol.get('user')==g.current_user() and pol.get('source') and pol.get('confirmed_utc') and g.positive_int(pol.get('max_concurrent_cpus'),'cpus')>=1 and g.positive_int(pol.get('max_job_cpu_minutes'),'minutes')>=MINUTES,'Unconfirmed budget')
    print('37D0 PREFLIGHT PASS | offline, review only',flush=True);return q,p

def load_refs(q,p):
    refs={};seen=set();roles=C.Counter();holds=0
    for r in b.rows(p['ref'],REF):
        a=r['refseq_protein'];tx=r['refseq_transcript'];req(a not in seen and re.fullmatch(r'(NP|XP)_\d+\.\d+',a) and re.fullmatch(r'(NM|XM)_\d+\.\d+',tx),'Reference ID '+a);seen.add(a)
        if (r['cds_state'],r['exon_state'])!=('EXACT_TRANSLATION','EXON_TOPOLOGY_PASS'):holds+=1;continue
        s=r['cds_sequence'];req(s and len(s)%3==0 and set(s)<=set('ACGT') and digest(s)==r['cds_sha256'],'CDS hash '+a)
        aa=''.join(b.CODE[s[i:i+3]] for i in range(0,len(s),3));pep=aa.removesuffix('*');req('*' not in pep and len(pep)==int(r['protein_length']) and digest(pep)==r['protein_sha256'],'Protein hash '+a)
        req(r['chrom'] in b.LENS and r['strand'] in ('+','-') and r['role'] in q['expected'],'Reference metadata '+a);roles[r['role']]+=1;refs[a]=r
    req(dict(roles)==q['expected'] and holds==q['expected_holds'] and len({r['refseq_transcript'] for r in refs.values()})==len(refs),'Reference denominator')
    exons=C.defaultdict(dict);segments=C.defaultdict(dict)
    for x in b.rows(p['top'],TOP):
        a=x['refseq_protein'];req(a in refs,'Unvalidated topology');r=refs[a];req(all(x[k]==r[k] for k in ('role','refseq_transcript','chrom','strand')),'Topology identity '+a)
        lo,hi,ordn,en=map(int,[x['start_1based'],x['end_1based'],x['ordinal_transcript_order'],x['exon_number']]);req(1<=lo<=hi<=b.LENS[r['chrom']] and ordn>0 and en>0,'Topology bounds')
        if x['kind']=='EXON':req(ordn==en and en not in exons[a],'Duplicate exon');exons[a][en]=(lo,hi)
        else:
            req(x['kind']=='CDS' and ordn not in segments[a],'Duplicate/invalid CDS');segments[a][ordn]=(lo,hi,int(x['cds_offset_0based']),en,int(x['phase']))
    for a,r in refs.items():
        es=exons[a];sg=segments[a];req(es and sg and set(es)==set(range(1,len(es)+1)) and set(sg)==set(range(1,len(sg)+1)),'Ordinal gap '+a)
        ss=[sg[i] for i in range(1,len(sg)+1)];ee=[es[i] for i in range(1,len(es)+1)];n=0
        for lo,hi,o,en,phase in ss:
            req(en in es and es[en][0]<=lo<=hi<=es[en][1] and o==n and phase==(-o)%3,'CDS topology '+a);n+=hi-lo+1
        req(n==len(r['cds_sequence']),'CDS length '+a)
        for arr in (ss,ee):
            req(arr==sorted(arr,key=lambda x:x[0],reverse=r['strand']=='-') and all(x[1]<y[0] for x,y in zip(sorted(arr),sorted(arr)[1:])),'Segment ordering '+a)
        r['segments']=ss;r['offsets']=[x[2] for x in ss]
    return refs

def pos_at(r,i):
    j=bisect.bisect_right(r['offsets'],i)-1;req(j>=0,'Bad CDS offset');lo,hi,o,en,_=r['segments'][j];p=lo+i-o if r['strand']=='+' else hi-i+o;req(lo<=p<=hi,'Inverse bounds');return p,en

def orient(r,base):return base if r['strand']=='+' else base.translate(b.COMP)
def consequence(wt,alt):return 'stop_retained' if wt==alt=='*' else 'stop_lost' if wt=='*' else 'stop_gained' if alt=='*' else 'synonymous' if wt==alt else 'missense'
def inverse(r,idx,target):
    s=r['cds_sequence'];j=idx-idx%3;codon=s[j:j+3];out=[]
    for i,ref in enumerate(codon):
        for alt in 'ACGT':
            if ref==alt or b.CODE[codon[:i]+alt+codon[i+1:]]!=target:continue
            pos,_=pos_at(r,j+i);out.append((r['chrom'],pos,orient(r,ref),orient(r,alt)))
    return sorted(out)
def map_one(r,seg,k):
    lo,hi,o,en,_=seg;req(k[0]==r['chrom'] and lo<=k[1]<=hi,'Forward bounds');i=o+(k[1]-lo if r['strand']=='+' else hi-k[1]);s=r['cds_sequence'];req(s[i]==orient(r,k[2]),'Cross-context REF conflict '+str(k));req(pos_at(r,i)==(k[1],en),'Roundtrip mismatch');j=i-i%3;codon=s[j:j+3];new=codon[:i%3]+orient(r,k[3])+codon[i%3+1:];wt,aa=b.CODE[codon],b.CODE[new];kind=consequence(wt,aa);inv=inverse(r,i,aa);req(k in inv,'Inverse failed');return i,en,codon,new,wt+str(i//3+1)+aa,kind,inv

def replay(q,p,refs,out):
    assigned={};prior={}
    for r in b.rows(p['baseline'],(*b.KEY,'mane_protein','expected_change','observed_change','ref_codon','alt_codon','cds_offset_1based','state')):
        k=b.key(r);req(k not in prior and r['state']=='EXACT_EXPECTED_CHANGE' and r['observed_change']==r['expected_change'],'Prior baseline state');prior[k]=r
    for r in b.rows(p['compact'],(*b.KEY,'mane_protein','change')):
        k=b.key(r);req(k not in assigned and k in prior and (r['mane_protein'],r['change'])==(prior[k]['mane_protein'],prior[k]['expected_change']),'Compact key drift');assigned[k]=(r['mane_protein'],r['change'])
    req(len(assigned)==q['expected_baseline'] and set(assigned)==set(prior),'Baseline count')
    by=C.defaultdict(list)
    for k in assigned:by[k[0]].append(k)
    for c in by:by[c].sort(key=lambda k:k[1:])
    positions={c:[k[1] for k in v] for c,v in by.items()};hits=C.Counter();miss=C.Counter();role=C.Counter();matched=set();counts=C.Counter();inv_multi=0;n=0
    with gzip.open(out/'all_coding_contexts.tsv.gz','xt',newline='',compresslevel=3) as f:
        w=csv.DictWriter(f,fieldnames=COLS,delimiter='\t',lineterminator='\n');w.writeheader()
        for a,r in sorted(refs.items()):
            c=r['chrom'];ks=by[c];ps=positions.get(c,[])
            for seg in r['segments']:
                lo,hi,*_=seg
                for k in ks[bisect.bisect_left(ps,lo):bisect.bisect_right(ps,hi)]:
                    i,en,oc,nc,ch,kind,inv=map_one(r,seg,k);is_assigned=assigned[k][0]==a
                    if is_assigned:
                        old=prior[k];req(k not in matched and (ch,oc,nc,str(i+1))==(assigned[k][1],old['ref_codon'],old['alt_codon'],old['cds_offset_1based']) and kind=='missense','Assigned context drift');matched.add(k)
                    hits[k]+=1;miss[k]+=kind=='missense';counts[(r['role'],kind)]+=1;role[r['role']]+=1;inv_multi+=len(inv)>1
                    item={name:r[name] for name in ('role','gene','gene_id','hgnc','refseq_transcript','ensembl_transcript','refseq_protein','ensembl_protein','protein_sha256','strand')};w.writerow(dict(zip(b.KEY,k),**item,exon_number=en,cds_offset_1based=i+1,ref_codon=oc,alt_codon=nc,change=ch,consequence=kind,first_codon=int(i<3),assigned_context=int(is_assigned),inverse_snv_keys_json=json.dumps(inv,separators=(',',':'))))
            n+=1
            if n%2000==0:print('CONTEXT REPLAY',n,'/',len(refs),flush=True)
    req(matched==set(assigned),'Assigned baseline missing')
    res=dict(baseline_alleles=len(assigned),assigned_replayed=len(matched),context_rows=sum(hits.values()),extra_context_rows=sum(hits.values())-len(assigned),multi_context_alleles=sum(v>1 for v in hits.values()),multi_missense_context_alleles=sum(v>1 for v in miss.values()),inverse_multiple_route_contexts=inv_multi,role_contexts=dict(role),consequences={r+'|'+k:v for (r,k),v in counts.items()},context_count_histogram=dict(sorted(C.Counter(hits.values()).items())))
    writej(out/'mapping_summary.json',res);return res

def audit():
    import resource  # Unix-only TRUBA accounting; not needed for inference.
    from ..hpc import resource_guard as g
    req(os.environ.get('STAGE37D0_APPROVED')=='YES','Approval required');alloc=g.allocation(1,2048);policy=g.verified_compute_policy(Path.cwd(),1,MINUTES)
    raw=subprocess.check_output(['scontrol','show','job','-o',alloc['job_id']],text=True,timeout=15);fields=dict(re.findall(r'(?:^|\s)([A-Za-z][A-Za-z0-9/]+)=([^\s]+)',raw));mt=re.fullmatch(r'(?:(\d+)-)?(\d+):(\d+):(\d+)',fields.get('TimeLimit',''));req(fields.get('Partition')=='debug' and fields.get('Account')==g.current_user() and 'gpu' not in (fields.get('AllocTRES','')+fields.get('ReqTRES','')).lower() and mt and int(mt[1] or 0)*86400+int(mt[2])*3600+int(mt[3])*60+int(mt[4])<=MINUTES*60 and fields.get('NumCPUs')=='1' and alloc['allocated_cpus']==1 and policy['observed_active_cpus']==1 and 2048<=alloc['allocated_mem_mib']<=2170,'Allocation mismatch')
    out=BASE/('result_'+alloc['job_id']);out.mkdir(parents=True,exist_ok=False);start=time.monotonic();cpu=time.process_time();stage='PREFLIGHT';err='';res={};rc=0;dur={}
    try:
        q,p=preflight();stage='INPUT_HASHES';t=time.monotonic()
        for tag,x in q['inputs'].items():b.verify(p[tag],x['sha256']);print('SHA PASS',tag,flush=True)
        dur[stage]=round(time.monotonic()-t,3);stage='REFERENCE_REPLAY';t=time.monotonic();refs=load_refs(q,p);dur[stage]=round(time.monotonic()-t,3);print('REFERENCE REPLAY PASS',len(refs),flush=True)
        stage='ALL_CODING_CONTEXTS';t=time.monotonic();res=replay(q,p,refs,out);dur[stage]=round(time.monotonic()-t,3);stage='DONE'
    except Exception as ex:err=repr(ex);rc=1;print('HOLD',stage,err,flush=True)
    report=dict(stage='37D0_v1',job_id=alloc['job_id'],status='MULTI_TRANSCRIPT_MAPPING_REVIEW_REQUIRED' if not rc else 'FAILED_OR_HOLD_37D0',failed_stage=stage if rc else None,error=err,allocation=dict(alloc,policy=policy),elapsed_seconds=round(time.monotonic()-start,3),cpu_seconds=round(time.process_time()-cpu,3),max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,stage_seconds=dur,script_sha256=sha(Path(__file__)),config_sha256=sha(CFG),output_sha256={x.name:sha(x) for x in sorted(out.iterdir()) if x.is_file()},results=res,**b.FLAGS,limitations=['Only prior exact Select and Plus Clinical CDS; 126 held references, noncoding contexts, other isoforms and rsID resolution not covered.','Inverse SNV routes are codon-level possibilities, not observed variants or score evidence. No scores are propagated to other contexts.','First-codon flag retained; initiation consequences not separately adjudicated.','Prior reference hashes and topology revalidated; no new genomic FASTA read. Scheduler accounting separate.'])
    writej(out/'report.json',report);print('REPORT',out/'report.json',report['status'],flush=True);return rc
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['preflight','audit']);a=parser.parse_args()
    if a.mode=='preflight':preflight()
    else:raise SystemExit(audit())
