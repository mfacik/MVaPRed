"""Lossless RaSP source score shards; native decimal values and HOLD logic preserved."""
import functools, gzip, hashlib, json, zipfile
from pathlib import Path

# decide, require, sha, fingerprint: shared helpers from rasp_lookup_v1.py
from .rasp_lookup_v1 import decide, require, sha, fingerprint
from .audit.stage32i_rasp import AA, MUT, raw_member

# Contains everything. It passed to raw_member so it returns all scores, not just one.
class All:
    def __contains__(self, item): return True

# This converts one archive member into a compact table. for every position, one score slot for each of the 20 amino acids.
def compact_member(z, meta):
    # The member is read with all its scores. Length, origin and sequence hash against the catalogue is checked.
    seq, origin, found = raw_member(z, meta['member'], meta, All())
    require(len(seq)==int(meta['sequence_length']) and origin==int(meta['source_origin1']) and hashlib.sha256(seq.encode('ascii')).hexdigest()==meta['source_sequence_sha256'], 'Native profile drift')

    # flat list: slot = position * 20 + amino acid index; None = no score
    vals=[None]*(len(seq)*20)
    
    for change,v in found.items():
        # The source sequence uses 0-based indexing, requiring the residue at the given position to match the reference (REF).
        m=MUT.fullmatch(change); i=int(m[2])-origin
        require(0<=i<len(seq) and m[1]==seq[i], 'Source coordinate drift')
        vals[i*20+AA.index(m[3])]=v[0]
    return {'sequence':seq,'origin':origin,'scores':vals}


# Same lookup as Lookup in rasp_lookup_v1.py, but reads from small hash-checked shard files instead of the original archive.
class PortableLookup:
    def __init__(self, root, expected_manifest_sha):

        # The manifest which is the list of allowed files and their hashes.
        self.root=Path(root); p=self.root/'manifest.json'; require(sha(p)==expected_manifest_sha,'Extension manifest hash mismatch'); self.manifest=json.loads(p.read_text())
        require(self.manifest['schema']=='mvapred-portable-extension-v1','Manifest schema')

        # seen = fingerprints of files already checked; open_shard / handle = the shard file currently open
        self.seen={}; self.open_shard=None; self.handle=None
        with gzip.open(self.verified('scores/RaSP/catalog.json.gz'),'rt',encoding='utf8') as f:self.data=json.load(f)
        require(self.data['schema']=='mvapred-rasp-portable-v1','Catalogue schema')

        # The 8 most recently loaded members are cached.
        self.load=functools.lru_cache(maxsize=8)(self._load)

    # Return a safe path to a file listed in the manifest; check size and SHA-256 once, then only detect later changes.
    def verified(self,n):
        require(n in self.manifest['files'] and not Path(n).is_absolute() and '..' not in Path(n).parts,'Unpinned portable file')
        p=self.root/n; require(p.is_file() and not any(x.is_symlink() for x in (p,*p.parents)),'Missing/unsafe portable file '+n)
        fp=fingerprint(p); x=self.manifest['files'][n]
        if n not in self.seen:
            require(p.stat().st_size==x['bytes'] and sha(p)==x['sha256'] and fingerprint(p)==fp,'Portable checksum mismatch '+n);self.seen[n]=fp
        else:require(self.seen[n]==fp,'Portable file changed '+n)
        return p

    # Reading the compact table of one member from its shard file. 
    def _load(self,member):
        loc=self.data['locations'][member];n=loc['shard'];p=self.verified(n)
        if n!=self.open_shard:
            if self.handle:self.handle.close()
            self.handle=zipfile.ZipFile(p);self.open_shard=n
        obj=json.loads(self.handle.read(loc['key']));self.verified(n);return obj

    # RaSP result for one substitution including protein ID, its full sequence, and a change such as "A123V".
    def query(self, protein, sequence, change):
        
        # validate the substitution: valid format, REF differs from ALT, position inside the sequence, REF residue matches
        m=MUT.fullmatch(change); require(m is not None and m[1]!=m[3] and int(m[2])<=len(sequence) and sequence[int(m[2])-1]==m[1],'Invalid protein substitution')

        # Protein that is not present in the catalogue is marked as a missing result.
        rec=self.data['proteins'].get(protein)
        
        if rec is None:return decide([])
        # the sequence given must be the one the catalogue was built for
        require(hashlib.sha256(sequence.encode('ascii')).hexdigest()==rec['sha256'],'Target sequence mismatch')
        pos=int(m[2])-1;items=[]

        # Only source members that cover the position are used.
        for meta in rec['members']:
            off=int(meta['mane_offset0']);n=int(meta['sequence_length']);origin=int(meta['source_origin1'])
            if not off<=pos<off+n:continue
            loc=self.data['locations'][meta['member']];self.verified(loc['shard']);x=self.load(meta['member']);seq=x['sequence'];values=x['scores']

            # the stored sequence must match the protein exactly (content, hash, start, appears once, table size n*20)
            require(seq==sequence[off:off+n] and hashlib.sha256(seq.encode('ascii')).hexdigest()==meta['source_sequence_sha256'] and x['origin']==origin and sequence.find(seq)==off and sequence.find(seq,off+1)<0 and len(values)==n*20,'Native reference drift')
            # the same substitution in the source sequence's own numbering
            src=f'{m[1]}{origin+pos-off}{m[3]}'
            # score = table slot for position, new amino acid.
            items.append(dict(member=meta['member'],source_change=src,historical_status=meta['historical_status'],mapping=meta['mapping'],score_ml=values[(pos-off)*20+AA.index(m[3])]))

        # The candidates are combined into one result.
        return decide(items)

    # The open shard is released. The cache is cleared.
    def close(self):
        if self.handle:self.handle.close()
        self.load.cache_clear()
    def __enter__(self):return self
    def __exit__(self,*exc):self.close()
