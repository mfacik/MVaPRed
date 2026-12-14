"""RaSP recorded-source audit only. Offline, Python 3.9 stdlib, no score transfer."""
import argparse, csv, gzip, hashlib, io, json, math, os, re, zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
from pathlib import Path

A=Path('output/audits')
DE=A/'rasp_stage29de_v1/result_7181993_20261211T104215843702Z'
HI=A/'rasp_stage29hi_v1/result_20261211T124341237645Z'
J=A/'rasp_stage29j_v2/result_20261211T131419180134Z/rasp_panel_readiness.tsv.gz'
MASTER=A/'reference_stage28c_v3_20261210T162945533241Z/master_reference.tsv.gz'
COMPACT=A/'score_stage30b_compact_v1/result_20261211T154554499808Z/candidate_scores.tsv.gz'
RAW=Path('data/protein/RaSP/source_audit/rasp_preds_alphafold_UP000005640_9606_HUMAN_v2.zip')
PINS={MASTER:'dc5f36016e2bb61d217e0b32f6aa77af5acf59d892c63190a04770cd137d5e8a',COMPACT:'3afb7f93defadd4478b4365b7fec1b1a75d4e4cee2a04b0a45b67410ba97c0c0',HI/'rasp_reference_exposure_review.tsv.gz':'4632dd86f0f448c68e02730df4be1f2531019fef0ce3ca0076fa3c1c3218a445',J:'403647885897ce4b496290284ba45681cec8e6a586cb80b362b2fa5ece94383b',DE/'member_reference_audit.tsv.gz':'a27ddb2fad658296063fae49b7ce7d63994d677b59dcd1811c87c7010597cbb6',DE/'rasp_fragment_evidence.tsv.gz':'db43da14826c09b587bf69c48a8871eed6152180787366b642ce987a805ac396'}
HEAD=['uniprot','pdbid','chainid','sequence','variant','wt_nlf','mt_nlf','score_ml_fermi','score_ml','b_factors']
KEY=['chrom','pos_1based','ref','alt']; PV=['mane_protein','change']; AA='ACDEFGHIKLMNPQRSTVWY'
MUT=re.compile(r'([ACDEFGHIKLMNPQRSTVWY])([1-9][0-9]*)([ACDEFGHIKLMNPQRSTVWY])\Z')
CHOSEN={'EXACT_SINGLE_OR_IDENTICAL','QUALITY_FIRST_CANDIDATE'}
ANCHOR={'CURRENT_GENE_EXACT_FULL','CURRENT_GENE_UNIQUE_EXACT_FRAGMENT'}
SCHEMAS={MASTER:['refseq_protein','sequence'], COMPACT:KEY+PV+['RaSP'], HI/'rasp_reference_exposure_review.tsv.gz':KEY+PV+['decision','accession','source_member','source_change','candidate_score_ml','historical_status'], J:KEY+PV+['decision','candidate_score_ml','historical_status','reference_ready_candidate'], DE/'member_reference_audit.tsv.gz':['member','accession','fragment','sequence_length','source_origin1','mane_protein','mane_offset0','mapping','source_sequence_sha256','crc_status'], DE/'rasp_fragment_evidence.tsv.gz':PV+['proof','accession','fragment','member','source_change','score_ml','score_ml_fermi','b_factors','edge_distance']}

def require(x,msg):
    if not x: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
    return h.hexdigest()
def table(p):
    with gzip.open(p,'rt',encoding='utf-8',newline='') as f:
        r=csv.DictReader(f,delimiter='\t'); require(r.fieldnames and len(set(r.fieldnames))==len(r.fieldnames) and set(SCHEMAS[p])<=set(r.fieldnames),'schema '+str(p))
        for row in r:
            require(None not in row and all(v is not None for v in row.values()),'ragged TSV '+str(p));yield row

def key(r):
    c=r['chrom'].removeprefix('chr');n=int(r['pos_1based']);a,b=r['ref'],r['alt'];require(c and n>0 and len(a)==len(b)==1 and a in 'ACGT' and b in 'ACGT' and a!=b,'invalid SNV');return c,n,a,b

def numstate(a,b):
    try:
        x,y=Decimal(a),Decimal(b)
        if not x.is_finite() or not y.is_finite():return 'NONFINITE'
        if x==y:return 'DECIMAL_EXACT'
        if math.isfinite(float(x)) and float(x)==float(y):return 'FLOAT_SERIALIZATION_EQUAL'
        return 'DIFFERENT'
    except (InvalidOperation,ValueError,OverflowError,TypeError):return 'NONNUMERIC'

def index(p):
    d={}
    for r in table(p):
        k=key(r);require(k not in d,'duplicate SNV '+str(p));d[k]=r
    return d

def plan():
    for p in PINS:
        require(p.is_file(),'missing '+str(p));next(table(p));print('INPUT',p,p.stat().st_size,flush=True)
    require(RAW.is_file() and RAW.stat().st_size==9044461374,'raw archive size')
    report=json.loads((DE/'report.json').read_text());require(report['stage']=='29DE-1.0.0' and report['job_id']=='7181993' and report['full_crc_verified'] is True and report['member_errors']==0,'prior report identity')
    for n in ('member_reference_audit.tsv.gz','rasp_fragment_evidence.tsv.gz'):require(report['output_sha256'][n]==PINS[DE/n],'prior output pin')
    require(re.fullmatch('[a-f0-9]{64}',report['input_sha256'][str(RAW)]),'raw archive prior pin')
    with zipfile.ZipFile(RAW) as z:
        names=[i.filename for i in z.infolist() if not i.is_dir()];require(len(names)==len(set(names)),'duplicate ZIP members');csvs=[n for n in names if n.lower().endswith('.csv')];require(len(csvs)==23392,'ZIP CSV count')
        with z.open(csvs[0]) as b, io.TextIOWrapper(b,encoding='utf-8-sig',newline='') as f:
            r=csv.reader(f);require(next(r)==HEAD,'raw header');x=next(r);require(len(x)==len(HEAD),'raw sample');print('RAW_SAMPLE',csvs[0],x[0],x[1],x[2],len(x[3]),x[4],x[8])
    print('RASP_SCHEMA_PLAN_PASS | full hashes and scan deferred to compute node',flush=True)
    return report['input_sha256'][str(RAW)]

def raw_member(z,name,meta,wanted):
    """Check row identity, unique substitutions and independently infer coordinate origin from minimum residue number."""
    seq=None;bits={};found={};acc=meta['accession'];pdb=f"AF-{acc}-F{meta['fragment']}-model_v2"
    with z.open(name) as b,io.TextIOWrapper(b,encoding='utf-8-sig',newline='') as f:
        r=csv.reader(f);require(next(r)==HEAD,'raw header '+name)
        for row in r:
            require(len(row)==10 and row[0]==acc and row[1]==pdb and row[2]=='A','row identity '+name)
            if seq is None:seq=row[3]
            require(row[3]==seq,'inconsistent source sequence '+name)
            m=MUT.fullmatch(row[4]);require(m,'bad substitution '+name);wt,pos,alt=m[1],int(m[2]),m[3]
            bit=1<<AA.index(alt);oldwt,mask=bits.get(pos,(wt,0));require(oldwt==wt and not mask&bit,'conflicting or duplicate raw substitution '+name);bits[pos]=(wt,mask|bit)
            if row[4] in wanted:found[row[4]]=(row[8],row[7],row[9])
    require(seq and bits,'empty score member '+name);origin=min(bits);end=max(bits)
    require(end-origin+1==len(seq)==len(bits),'incomplete position profile '+name)
    require(all(seq[p-origin]==v[0] for p,v in bits.items()),'raw WT mismatch '+name)
    return seq,origin,found

def mapstate(seq,origin,m,p,v,src,master):
    a,b=MUT.fullmatch(v),MUT.fullmatch(src)
    if not a or not b or p not in master:return 'HOLD_BAD_TARGET'
    s=master[p];off=s.find(seq);j=int(b[2])-origin;t=int(a[2])-1
    if off<0 or s.find(seq,off+1)>=0:return 'HOLD_FRAGMENT_NOT_UNIQUE'
    if not (0<=j<len(seq) and 0<=t<len(s) and a[1]==b[1]==seq[j]==s[t] and a[3]==b[3] and a[1]!=a[3] and off+j==t):return 'HOLD_RESIDUE_MAPPING'
    if (m['mane_protein']!=p or m['mapping'] not in ANCHOR or m['crc_status']!='CRC_OK_FULL_ROWS' or int(m['mane_offset0'])!=off or int(m['source_origin1'])!=origin or int(m['sequence_length'])!=len(seq) or hashlib.sha256(seq.encode()).hexdigest()!=m['source_sequence_sha256']):return 'HOLD_PRIOR_REFERENCE_CONFLICT'
    return 'FULL_SEQUENCE' if seq==s else 'UNIQUE_EXACT_FRAGMENT'

def audit():
    require(re.fullmatch(r'\d+',os.environ.get('SLURM_JOB_ID','')),'compute node required')
    rawpin=plan();pins={**PINS,RAW:rawpin}
    for p,h in pins.items():require(sha(p)==h,'SHA mismatch '+str(p));print('SHA PASS',p.name,flush=True)
    master={}
    for r in table(MASTER):require(r['refseq_protein'] not in master,'duplicate master');master[r['refseq_protein']]=r['sequence']
    # Keep compact tuples, not wide score dictionaries.
    compact={};seen=set()
    for r in table(COMPACT):
        k=key(r);require(k not in compact,'duplicate compact');compact[k]=(r['mane_protein'],r['change'],r['RaSP'])
    hist=index(HI/'rasp_reference_exposure_review.tsv.gz');readiness=index(J)
    require(len(compact)==len(hist)==len(readiness)==195077 and compact.keys()==hist.keys()==readiness.keys(),'universe mismatch')
    wanted=defaultdict(set);targets=defaultdict(list);counts=Counter();selectedpv=set()
    for k,(p,v,s) in compact.items():
        h,j=hist[k],readiness[k];require((p,v)==tuple(h[x] for x in PV)==tuple(j[x] for x in PV),'protein key mismatch')
        require(all(h[x]==j[x] for x in ('decision','candidate_score_ml','historical_status')),'29HI/29J mismatch')
        require(j['reference_ready_candidate'] in ('0','1'),'ready flag');ready=j['reference_ready_candidate']=='1';chosen=h['decision'] in CHOSEN
        require(ready==(h['historical_status'].startswith('HISTORICAL_') and h['historical_status'].endswith('_CORROBORATED')),'historical flag')
        require((bool(s)==ready) and (not ready or numstate(s,h['candidate_score_ml'])=='DECIMAL_EXACT'),'compact score mismatch')
        counts['rows']+=1;counts['ready']+=ready;counts['chosen']+=chosen;counts['chosen_historical_hold']+=chosen and not ready
        if chosen:
            require(h['source_member'] and h['source_change'] and h['accession'],'missing source link');require(numstate(h['candidate_score_ml'],h['candidate_score_ml'])=='DECIMAL_EXACT','nonfinite candidate')
            m=h['source_member'];wanted[m].add(h['source_change']);targets[m].append((k,p,v,s,h['accession'],h['source_change'],h['candidate_score_ml'],h['decision'],h['historical_status'],ready));selectedpv.add((p,v))
    require((counts['chosen'],counts['ready'],counts['chosen_historical_hold'])==(171787,171076,711),'coverage mismatch')
    del hist,readiness,compact
    meta={}
    for r in table(DE/'member_reference_audit.tsv.gz'):
        if r['member'] in wanted:require(r['member'] not in meta,'duplicate metadata');meta[r['member']]=r
    require(meta.keys()==wanted.keys(),'missing metadata')
    alternatives=defaultdict(set);links=Counter()
    for r in table(DE/'rasp_fragment_evidence.tsv.gz'):
        pv=tuple(r[x] for x in PV)
        if pv in selectedpv and r['proof'] in ANCHOR:
            require(numstate(r['score_ml'],r['score_ml'])=='DECIMAL_EXACT','nonfinite prior evidence');alternatives[pv].add((r['member'],r['source_change'],Decimal(r['score_ml'])))
            links['anchored_prior_rows']+=1
    out=A/'stage32i_rasp_v1'/('result_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ'));out.mkdir(parents=True,exist_ok=False)
    states=Counter();decisions=Counter();examples=[];done=0
    with zipfile.ZipFile(RAW) as z,gzip.open(out/'score_link_review.tsv.gz','wt',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(KEY+PV+['member','source_change','prior_score','compact_score','raw_score','numeric_state','reference_state','decision','historical_status','prior_alternative_links','prior_distinct_scores'])
        names=set(z.namelist());require(wanted.keys()<=names,'missing requested members')
        for info in z.infolist():
            name=info.filename
            if name not in wanted:continue
            seq,origin,found=raw_member(z,name,meta[name],wanted[name]);done+=1
            for k,p,v,s,acc,src,prior,d,h,ready in targets[name]:
                a=alternatives[p,v];raw=found.get(src,('','',''))[0];ns=numstate(raw,prior) if src in found else 'HOLD_MISSING_CELL';ms=mapstate(seq,origin,meta[name],p,v,src,master)
                if meta[name]['accession']!=acc or (name,src,Decimal(prior)) not in a:ms='HOLD_PRIOR_LINK'
                label='READY' if ready else 'HISTORICAL_HOLD';states['|'.join((label,ns,ms))]+=1;distinct=len({x[2] for x in a});decisions['|'.join((d,'PRIOR_SCORE_CONFLICT' if distinct>1 else 'PRIOR_SINGLE_OR_IDENTICAL'))]+=1
                w.writerow([*k,p,v,name,src,prior,s,raw,ns,ms,d,h,len(a),distinct])
                if (ns not in ('DECIMAL_EXACT','FLOAT_SERIALIZATION_EQUAL') or ms.startswith('HOLD')) and len(examples)<15:examples.append([k,p,v,name,ns,ms])
            if done%500==0:print('RASP MEMBERS',done,'/',len(wanted),flush=True)
    require(done==len(wanted) and sum(states.values())==counts['chosen'],'audit partition mismatch')
    report={'status':'RASP_RAW_SELECTED_CELL_AND_PRIOR_FRAGMENT_DIAGNOSTIC_ONLY','counts':dict(counts),'selected_members':done,'states':dict(states),'decisions':dict(decisions),'prior_links':dict(links),'examples':examples,'input_sha256':{str(p):h for p,h in pins.items()},'prior_report_sha256':sha(DE/'report.json'),'script_sha256':sha(Path(__file__)),'output_sha256':{'score_link_review.tsv.gz':sha(out/'score_link_review.tsv.gz')},'limitations':['Raw archive hash compared to prior local 29DE digest, not publisher checksum.','Selected members and cells only; prior alternative links not independently replayed.','Fragment mapping is sequence evidence, not independent gene, structural coordinate or training membership certification.','Quality-first rule is project-defined; no accuracy or fallback activation.'],'panel_modified':False,'score_transfer':False,'dataset_build':False,'benchmark':False,'training':False,'certified_independent':0}
    with (out/'report.json').open('x') as f:json.dump(report,f,indent=2,allow_nan=False)
    print('REPORT',out/'report.json',flush=True);print(report['status'],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['plan','audit']);a=p.parse_args();{'plan':plan,'audit':audit}[a.mode]()
