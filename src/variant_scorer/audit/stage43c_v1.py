"""Read-only end-to-end score replay, no fitting or labelled evaluation."""
import ast, collections, json, math, os, re,  subprocess, sys, time, traceback
from pathlib import Path
from .. import mvapred_cli_v1 as cli
from ..hpc import resource_guard as g
from ..ridge_model_v1 import score_one
from ..rasp_lookup_v1 import sha
BASE=Path('output/audits/stage43c_v1');req=cli.req

def quota():
    print('USER QUOTA',g.live_quota(Path.cwd(),512*1024**2,500),flush=True)
    group=subprocess.check_output(['id','-gn'],text=True,timeout=10).strip();u=g.parse_lfs(subprocess.check_output(['lfs','quota','-g',group,'/arf'],text=True,timeout=15,env={**os.environ,'LC_ALL':'C'}));ds=[x for x in u[1:3] if x];fs=[x for x in u[4:6] if x];req(ds and fs,'Group quota unavailable');print('GROUP QUOTA',g.check_capacity((min(ds),min(fs)),u,512*1024**2,500),flush=True)

def preflight():
    q,iq,m=cli.metadata();cli.pin(q['development']['path'],q['development']['sha256']);quota();p=json.loads(cli.safe('configs/verified_hpc_limits.json').read_text());req(p.get('confirmed') is True and p.get('user')==g.current_user() and p.get('max_concurrent_cpus',0)>=2 and p.get('max_job_cpu_minutes',0)>=60,'Local CPU policy HOLD');print('43C PREFLIGHT PASS; metadata only; no fit',flush=True)

def same(x,y):return x is None and y is None or x is not None and y is not None and math.isclose(x,y,rel_tol=1e-12,abs_tol=1e-12)

def compare_sample(old,new):
    fields=('refseq_protein','refseq_transcript','ensembl_protein','ensembl_transcript','gene','role','strand','exon','cds_offset_0based','protein_sha256','cds_sha256','wt_codon','alt_codon','change')
    if any(old[f]!=new[f] for f in fields):return ['context']
    drift=[]
    for f in cli.FEATURES[:-1]:
        a=old['scores'][f];b=new['scores'][f]
        if f in cli.FEATURES[:4]:a=cli.unique_native(a['candidates'])
        if not same(a['score'],b['score']) or a['status']!=b['status']:drift.append(f)
    return drift

def dev_samples(q):
    p=cli.pin(q['development']['path'],q['development']['sha256']);groups=collections.defaultdict(list);n=0
    for r in cli.b.rows(p,('chrom','pos_1based','ref','alt',*cli.FEATURES)):
        k=cli.parse_variant(':'.join(r[x] for x in ('chrom','pos_1based','ref','alt')));v={f:float(r[f]) if r[f] else None for f in cli.FEATURES};req(all(x is None or math.isfinite(x) for x in v.values()),'Nonfinite development source');pattern=('both' if v['RaSP'] is not None and v['ThermoMPNN'] is not None else 'rasp_only' if v['RaSP'] is not None else 'thermo_only' if v['ThermoMPNN'] is not None else 'neither');n+=1
        if len(groups[pattern])<4:groups[pattern].append((k,v,pattern))
    req(n==7280 and set(groups)=={'both','rasp_only','thermo_only','neither'} and all(len(v)==4 for v in groups.values()),'Development replay sample coverage');return [x for group in sorted(groups) for x in groups[group]]

def replay(e):
    q=e.q;s=json.loads(cli.pin(q['samples']['path'],q['samples']['sha256']).read_text());expected=collections.defaultdict(list)
    for x in s['contexts']:expected[tuple(x['query'])].append(x)
    results=[];drift=[];seen=0
    for k in map(tuple,s['queries']):
        r=e.query(k);actual={x['refseq_protein']:x for x in r['contexts'] if x['consequence']=='missense'};old={x['refseq_protein']:x for x in expected[k]};bad=[]
        if set(actual)!=set(old):bad.append('context set')
        for prot in sorted(set(actual)&set(old)):
            dif=compare_sample(old[prot],actual[prot]);bad.extend(prot+':'+f for f in dif);seen+=1
        if bad:drift.append(dict(query=k,differences=bad))
        results.append(r);print('GENOMIC REPLAY',len(results),'/',len(s['queries']),'PASS' if not bad else 'HOLD',flush=True)
    dev=[]
    for k,v,pattern in dev_samples(q):
        r=e.query(k);matches=[];diffs=[];expected_score=score_one(e.model,v)['score']
        for x in r['contexts']:
            if x['consequence']!='missense':continue
            dif=[f for f in cli.FEATURES if not same(v[f],x['scores'][f]['score'])]
            if not same(expected_score,x['model']['score']):dif.append('model_score')
            if not dif:matches.append(x['refseq_protein'])
            else:diffs.append(dict(protein=x['refseq_protein'],features=dif))
        item=dict(query=k,pattern=pattern,matching_contexts=matches,differences=diffs);dev.append(item)
        if not matches:drift.append(item)
        print('DEVELOPMENT SCORE REPLAY',len(dev),'/ 16',pattern,'PASS' if matches else 'HOLD',flush=True)
    return dict(query_count=len(results),context_count=seen,development_samples=len(dev),drift=drift,genomic_results=results,development_replay=dev)

def audit():
    import resource  # Unix-only TRUBA accounting; not needed for inference.
    req(os.environ.get('STAGE43C_V1_APPROVED')=='YES','Explicit approval required');al=g.allocation(2,4096);pol=g.verified_compute_policy(Path.cwd(),2,30);req(al['allocated_cpus']==2 and 4096<=al['allocated_mem_mib']<=4608 and pol['observed_active_cpus']==2,'Allocation drift');raw=subprocess.check_output(['scontrol','show','job','-o',al['job_id']],text=True,timeout=15);f=dict(re.findall(r'(?:^|\s)([A-Za-z][A-Za-z0-9/]+)=([^\s]+)',raw));req(f.get('Partition')=='debug' and f.get('Account')==g.current_user() and f.get('TimeLimit')=='00:30:00' and f.get('NumCPUs')=='2' and 'gpu' not in (f.get('AllocTRES','')+f.get('ReqTRES','')).lower(),'Allocation policy drift')
    run=BASE/('result_'+al['job_id']);run.mkdir(parents=True,exist_ok=False);start=time.monotonic();cpu=time.process_time();err='';stats={}
    try:
        preflight()
        with cli.Engine() as e:results=replay(e)
        stats={k:v for k,v in results.items() if k not in ('genomic_results','development_replay')};(run/'replay.json').write_text(json.dumps(results,indent=2,allow_nan=False));req(stats['query_count']==48 and stats['context_count']==49 and stats['development_samples']==16 and not stats['drift'],'End-to-end replay HOLD')
    except Exception as ex:err=repr(ex);traceback.print_exc()
    r=dict(job_id=al['job_id'],status='LOCAL_CLI_REPLAY_PASS' if not err else 'HOLD',error=err,allocation=dict(al,policy=pol),elapsed_seconds=time.monotonic()-start,cpu_seconds=time.process_time()-cpu,max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,results=stats,model_changed=False,A_C_evaluated=False,certified_independent=0,output_sha256={p.name:sha(p) for p in run.iterdir() if p.is_file()},limitations=['Local candidate-score policy only, not clinical validation; no new fit.','GRCh38 MANE SNVs only, no rsID resolution or remote data access.','B replay matches numerical vector and model score in at least one mapped context; no labels used.','No exhaustive genome-wide numerical replay, no independence certification.'])
    (run/'report.json').write_text(json.dumps(r,indent=2,allow_nan=False));print('REPORT',run/'report.json',r['status'],flush=True);return int(bool(err))
if __name__=='__main__':
    if sys.argv[1:]==['preflight']:preflight()
    elif sys.argv[1:]==['audit']:raise SystemExit(audit())
    else:raise SystemExit('Usage: preflight | audit')
