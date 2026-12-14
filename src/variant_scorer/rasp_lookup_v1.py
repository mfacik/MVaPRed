"""Read-only RaSP lookup from verified member catalogue and original archive.
No model training, no cross-protein transfer, no network. Python stdlib only.
"""
import gzip, hashlib, json, math, re, zipfile
from decimal import Decimal, InvalidOperation
from pathlib import Path
from .audit.stage32i_rasp import raw_member, MUT, AA

GOOD={'HISTORICAL_EXACT_FULL_CORROBORATED','HISTORICAL_UNIQUE_FRAGMENT_CORROBORATED'}

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
    return h.hexdigest()

def fingerprint(p):
    s=Path(p).stat();return [s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns]

def require(ok,msg):
    if not ok:raise RuntimeError(msg)

def decide(items):
    """Any competing finite value is a conflict, even if its historical link is HOLD."""
    if not items:return {'score':None,'status':'MISSING_NO_MAPPED_SOURCE','sources':[]}
    values=set();supported=False;missing=False
    for x in items:
        s=x.get('score_ml')
        if s is None:missing=True;continue
        try:d=Decimal(s)
        except (InvalidOperation,ValueError,TypeError):missing=True;continue
        if not d.is_finite() or not math.isfinite(float(d)):missing=True;continue
        values.add(d);supported|=x['historical_status'] in GOOD
    if len(values)>1:state='HOLD_SOURCE_CONFLICT'
    elif missing:state='HOLD_INCOMPLETE_SOURCE_CELL'
    elif not values:state='MISSING_NO_FINITE_CELL'
    elif not supported:state='HOLD_HISTORICAL'
    else:state='VERIFIED_NATIVE_CANDIDATE'
    return {'score':float(next(iter(values))) if state=='VERIFIED_NATIVE_CANDIDATE' else None,'status':state,'sources':items}

class Lookup:
    def __init__(self,catalog,archive,expected_catalog_sha):
        require(sha(catalog)==expected_catalog_sha,'RaSP catalogue hash mismatch')
        with gzip.open(catalog,'rt',encoding='utf8') as f:self.data=json.load(f)
        require(self.data['schema']=='mvapred-rasp-catalog-v1','RaSP catalogue schema')
        self.archive=Path(archive)
        require(fingerprint(self.archive)==self.data['archive_fingerprint'],'Archive changed or moved; rebuild catalogue')
        self.z=zipfile.ZipFile(self.archive)
    def close(self):self.z.close()
    def __enter__(self):return self
    def __exit__(self,*exc):self.close()
    def query(self,protein,sequence,change):
        m=MUT.fullmatch(change)
        require(m is not None and m[1]!=m[3] and int(m[2])<=len(sequence) and sequence[int(m[2])-1]==m[1],'Invalid protein substitution')
        require(fingerprint(self.archive)==self.data['archive_fingerprint'],'Archive changed')
        rec=self.data['proteins'].get(protein)
        if rec is None:return decide([])
        require(hashlib.sha256(sequence.encode('ascii')).hexdigest()==rec['sha256'],'Target sequence mismatch')
        pos=int(m[2])-1;items=[]
        for meta in rec['members']:
            off=int(meta['mane_offset0']);n=int(meta['sequence_length']);origin=int(meta['source_origin1'])
            if not off<=pos<off+n:continue
            src=f'{m[1]}{origin+pos-off}{m[3]}'
            seq,actual_origin,found=raw_member(self.z,meta['member'],meta,{src})
            require(seq==sequence[off:off+n] and hashlib.sha256(seq.encode('ascii')).hexdigest()==meta['source_sequence_sha256'] and actual_origin==origin and sequence.find(seq)==off and sequence.find(seq,off+1)<0,'Native reference drift')
            items.append(dict(member=meta['member'],source_change=src,historical_status=meta['historical_status'],mapping=meta['mapping'],score_ml=found[src][0] if src in found else None))
        require(fingerprint(self.archive)==self.data['archive_fingerprint'],'Archive changed during read')
        return decide(items)
