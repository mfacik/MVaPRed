"""Lossless RaSP source score shards; native decimal values and HOLD logic preserved."""
import functools, gzip, hashlib, json, zipfile
from pathlib import Path
from .rasp_lookup_v1 import decide, require, sha, fingerprint
from .audit.stage32i_rasp import AA, MUT, raw_member

class All:
    def __contains__(self, item): return True

def compact_member(z, meta):
    seq, origin, found = raw_member(z, meta['member'], meta, All())
    require(len(seq)==int(meta['sequence_length']) and origin==int(meta['source_origin1']) and hashlib.sha256(seq.encode('ascii')).hexdigest()==meta['source_sequence_sha256'], 'Native profile drift')
    vals=[None]*(len(seq)*20)
    for change,v in found.items():
        m=MUT.fullmatch(change); i=int(m[2])-origin
        require(0<=i<len(seq) and m[1]==seq[i], 'Source coordinate drift')
        vals[i*20+AA.index(m[3])]=v[0]
    return {'sequence':seq,'origin':origin,'scores':vals}

class PortableLookup:
    def __init__(self, root, expected_manifest_sha):
        self.root=Path(root); p=self.root/'manifest.json'; require(sha(p)==expected_manifest_sha,'Extension manifest hash mismatch'); self.manifest=json.loads(p.read_text())
        require(self.manifest['schema']=='mvapred-portable-extension-v1','Manifest schema')
        self.seen={}; self.open_shard=None; self.handle=None
        with gzip.open(self.verified('scores/RaSP/catalog.json.gz'),'rt',encoding='utf8') as f:self.data=json.load(f)
        require(self.data['schema']=='mvapred-rasp-portable-v1','Catalogue schema')
        self.load=functools.lru_cache(maxsize=8)(self._load)
    def verified(self,n):
        require(n in self.manifest['files'] and not Path(n).is_absolute() and '..' not in Path(n).parts,'Unpinned portable file')
        p=self.root/n; require(p.is_file() and not any(x.is_symlink() for x in (p,*p.parents)),'Missing/unsafe portable file '+n)
        fp=fingerprint(p); x=self.manifest['files'][n]
        if n not in self.seen:
            require(p.stat().st_size==x['bytes'] and sha(p)==x['sha256'] and fingerprint(p)==fp,'Portable checksum mismatch '+n);self.seen[n]=fp
        else:require(self.seen[n]==fp,'Portable file changed '+n)
        return p
    def _load(self,member):
        loc=self.data['locations'][member];n=loc['shard'];p=self.verified(n)
        if n!=self.open_shard:
            if self.handle:self.handle.close()
            self.handle=zipfile.ZipFile(p);self.open_shard=n
        obj=json.loads(self.handle.read(loc['key']));self.verified(n);return obj
    def query(self, protein, sequence, change):
        m=MUT.fullmatch(change); require(m is not None and m[1]!=m[3] and int(m[2])<=len(sequence) and sequence[int(m[2])-1]==m[1],'Invalid protein substitution')
        rec=self.data['proteins'].get(protein)
        if rec is None:return decide([])
        require(hashlib.sha256(sequence.encode('ascii')).hexdigest()==rec['sha256'],'Target sequence mismatch')
        pos=int(m[2])-1;items=[]
        for meta in rec['members']:
            off=int(meta['mane_offset0']);n=int(meta['sequence_length']);origin=int(meta['source_origin1'])
            if not off<=pos<off+n:continue
            loc=self.data['locations'][meta['member']];self.verified(loc['shard']);x=self.load(meta['member']);seq=x['sequence'];values=x['scores']
            require(seq==sequence[off:off+n] and hashlib.sha256(seq.encode('ascii')).hexdigest()==meta['source_sequence_sha256'] and x['origin']==origin and sequence.find(seq)==off and sequence.find(seq,off+1)<0 and len(values)==n*20,'Native reference drift')
            src=f'{m[1]}{origin+pos-off}{m[3]}'
            items.append(dict(member=meta['member'],source_change=src,historical_status=meta['historical_status'],mapping=meta['mapping'],score_ml=values[(pos-off)*20+AA.index(m[3])]))
        return decide(items)
    def close(self):
        if self.handle:self.handle.close()
        self.load.cache_clear()
    def __enter__(self):return self
    def __exit__(self,*exc):self.close()
