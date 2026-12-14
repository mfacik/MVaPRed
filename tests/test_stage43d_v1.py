import hashlib,json,io,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from urllib.request import Request
from src.variant_scorer import network_v1 as n

def record(seq='NC_000011.10',assembly='GRCh38.p14'):
    return {'refsnp_id':'334','primary_snapshot_data':{'placements_with_allele':[{'seq_id':seq,'placement_annot':{'seq_id_traits_by_assembly':[{'assembly_name':assembly}]},'alleles':[{'allele':{'spdi':{'seq_id':seq,'position':5227001,'deleted_sequence':'T','inserted_sequence':a}}} for a in ['T','A','G','TA']]}]}}
class Tests(unittest.TestCase):
    def test_multiallelic(self):
        r=n.resolve_record(record(),'334');self.assertEqual(r['variants'],[['11',5227002,'T','A'],['11',5227002,'T','G']]);self.assertEqual(r['unsupported_allele_records'],1)
    def test_old_assembly(self):
        with self.assertRaises(RuntimeError):n.resolve_record(record('NC_000011.9','GRCh37.p13'),'334')
    def test_wrong_id(self):
        with self.assertRaises(RuntimeError):n.resolve_record(record(),'335')
    def test_merged(self):
        with self.assertRaises(RuntimeError):n.resolve_record({'refsnp_id':'334','merged_snapshot_data':{}},'334')
    def test_unsafe_path(self):
        for p in ('../x','/tmp/x',r'\tmp\x',r'C:\tmp\x','C:relative',r'\\server\share\x',r'folder\..\x','x:stream','NUL','x/CON.txt','folder/.. /x','folder/file.'):
            with self.assertRaises(RuntimeError):n.safe(p)
    def test_redirect_token(self):
        req=Request('https://huggingface.co/x');req.add_unredirected_header('Authorization','Bearer fake');new=n.Redirect().redirect_request(req,None,302,'',{},'https://cdn.example/x');self.assertIsNone(new.get_header('Authorization'))
    def test_redirect_insecure(self):
        with self.assertRaises(RuntimeError):n.Redirect().redirect_request(Request('https://huggingface.co/x'),None,302,'',{},'http://cdn.example/x')
    def test_download_hash_and_cache(self):
        data=b'test';h=hashlib.sha256(data).hexdigest();q={'repository':'example/repo','revision':'0'*40,'files':{'x':{'sha256':h,'feature':'reference'}}};m={'files':{'x':{'bytes':4,'sha256':h}}}
        with tempfile.TemporaryDirectory(dir='.') as d,patch.object(n,'CACHE',Path(d).relative_to(Path.cwd()) if Path(d).is_absolute() else Path(d)),patch.object(n,'response',return_value=io.BytesIO(data)) as get:
            r=n.Remote(q,'fake');r.manifest=m;p=r.file('x',True);self.assertEqual(p.read_bytes(),data);self.assertEqual(r.file('x'),p);self.assertEqual(get.call_count,1);p.write_bytes(b'xxxx');self.assertRaises(RuntimeError,r.file,'x')
    def test_reject_bad_download(self):
        q={'repository':'example/repo','revision':'0'*40,'files':{'x':{'sha256':'0'*64}}};m={'files':{'x':{'bytes':4,'sha256':'0'*64}}}
        with tempfile.TemporaryDirectory(dir='.') as d,patch.object(n,'CACHE',Path(d).relative_to(Path.cwd()) if Path(d).is_absolute() else Path(d)),patch.object(n,'response',return_value=io.BytesIO(b'test')):
            r=n.Remote(q,'fake');r.manifest=m;self.assertRaises(RuntimeError,r.file,'x',True);self.assertFalse((Path(d)/'files/x').exists())
    def test_missing_cache(self):
        q={'repository':'example/repo','revision':'0'*40,'files':{'x':{'sha256':'0'*64}}};m={'files':{'x':{'bytes':4,'sha256':'0'*64}}}
        with tempfile.TemporaryDirectory(dir='.') as d,patch.object(n,'CACHE',Path(d).relative_to(Path.cwd()) if Path(d).is_absolute() else Path(d)):
            r=n.Remote(q);r.manifest=m;self.assertRaises(RuntimeError,r.file,'x')
    def test_key(self):self.assertEqual(n.parse_key('chr2:240873047:a:g'),['2',240873047,'A','G'])
    def test_manifest_pin(self):
        data={'repository':'example/repo','version':'v','genome':'GRCh38','mane':'1.5','files':{'x':{'sha256':'1'*64,'feature':'reference','bytes':4}}};b=n.jsonbytes(data);q={'repository':'example/repo','revision':'0'*40,'version':'v','manifest_sha256':hashlib.sha256(b).hexdigest(),'files':{'x':{'sha256':'1'*64,'feature':'reference'}}}
        with tempfile.TemporaryDirectory(dir='.') as d,patch.object(n,'CACHE',Path(d).relative_to(Path.cwd()) if Path(d).is_absolute() else Path(d)),patch.object(n,'small',return_value=b):
            r=n.Remote(q,'fake');self.assertEqual(r.manifest_check(True),data);self.assertEqual(r.manifest_check(),data);r.manifest_path.write_bytes(b'bad');self.assertRaises(RuntimeError,r.manifest_check)
    def test_selector(self):
        from unittest.mock import MagicMock
        r=MagicMock();r.file.side_effect=lambda name,*a:name
        def rows(name):
            if 'topology' in name:return [{'kind':'CDS','start_1based':'10','end_1based':'20','chrom':'1','refseq_protein':'p'}]
            if 'transcript_reference' in name:return [{'refseq_protein':'p','cds_state':'EXACT_TRANSLATION','exon_state':'EXON_TOPOLOGY_PASS','protein_sha256':'x'}]
            return [{'sequence_sha256':'x','shard':'scores_00001.npz'},{'sequence_sha256':'z','shard':'scores_00002.npz'}]
        with patch.object(n,'rows',side_effect=rows):names=n.select_names(r,[('1',15,'A','G')])
        self.assertEqual(len(names),16);self.assertIn('scores/ESM1b/scores_00001.npz',names);self.assertNotIn('scores/ESM1b/scores_00002.npz',names)
