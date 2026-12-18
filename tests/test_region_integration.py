"""Exercise CLI annotation output, pinned transport and model separation."""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch, MagicMock

from src.variant_scorer import client, clinical_panel, region_annotations as ra
from src.variant_scorer import region_remote as rr, region_integration as ri


# Builds a tiny fake Region Atlas on disk and runs the region annotation step against it, so no real data or network is needed.
class RegionIntegrationTests(unittest.TestCase):
    # Create a temporary atlas folder with one 10-residue protein and its region files.
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(dir='.')
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.cache = (self.root/'cache').relative_to(Path.cwd())
        self.data = self.root/'atlas'
        self.data.mkdir()
        # Fake protein sequence; its SHA-256 is the key the atlas uses to find it.
        seq = 'ACDEFGHIKL'
        h = hashlib.sha256(seq.encode()).hexdigest()
        # One missense context as the clinical panel would return it (score already computed).
        self.context = dict(consequence='missense', ensembl_protein='ENSP000001.2',
                            protein_sha256=h, protein_position=5, change='F5A',
                            scores={'RaSP': {'score': -1.2}}, model=dict(status='RESEARCH_SCORE',
                            mode='ANY_SCORE', score=0.55, threshold=0.3216067396538987,
                            classification='LP_P', available_features=1))
        # Atlas files are split into shards by protein hash; write the protein row and its regions.
        shard = ra.bucket(h)
        self.write(f'proteins/{shard}.tsv.gz',ra.BRIDGE_FIELDS,
                   [['ENSP000001.2',h,'["P00001"]',seq]])
        # Five regions over the protein: four verified native regions and one unverified
        # (mobidb disorder) candidate that must not get benchmark metrics.
        self.write(f'intervals/{shard}.tsv.gz',ra.INTERVAL_FIELDS,[
            ['InterPro','P00001',h,1,10,'InterPro:IPR000001','Water transporter','DOMAIN','I','i:1','NATIVE_REGION_EXACT_SEQUENCE'],
            ['InterPro','P00001',h,2,8,'Signature:PFAM:PF00111','Channel family','MEMBER_SIGNATURE','I','i:2','NATIVE_REGION_EXACT_SEQUENCE'],
            ['UniProt','P00001',h,5,5,'UniProt:BINDING:Water','Water','BINDING_SITE','U','u:1','NATIVE_REGION_EXACT_SEQUENCE'],
            ['UniProt','P00001',h,2,9,'UniProt:TRANSMEM','TRANSMEM','TRANSMEMBRANE','U','u:2','NATIVE_REGION_EXACT_SEQUENCE'],
            ['mobidb','P00001',h,4,6,'mobidb:prediction-disorder','prediction-disorder','DISORDER','M','m:1','NATIVE_INTERVAL_CANDIDATE']
        ])
        # Fake regional performance rows for both models and three region categories.
        metrics = [dict(mode=mode,region=category,cohort='A_STRICT_CANDIDATE',
                        n=12,positive=5,negative=7,sensitivity=0.8,specificity=0.9,
                        accuracy=0.85,balanced_accuracy=0.85,mcc=0.7,f1=0.8,auroc=0.9,auprc=0.85)
                   for mode in ('ANY_SCORE','ALL12') for category in ('DOMAIN','BINDING_SITE','DISORDER')]
        (self.data/'regional_metrics.json').write_text(json.dumps(dict(primary_job='123',rows=metrics)))
        # Manifest with size and hash of every atlas file, like the real pinned release.
        files={p.relative_to(self.data).as_posix():dict(bytes=p.stat().st_size,sha256=ra.sha(p))
               for p in self.data.rglob('*') if p.is_file()}
        self.manifest=dict(schema='mvapred_region_atlas_v1',atlas_run='fixture',
                           source_releases={'UniProt':'test','InterPro':None,'mobidb':None},
                           benchmark_model={'experiment':'frozen_ridge','binary_thresholds':
                               {'ANY_SCORE':0.3216067396538987,'ALL12':0.41809828134762544}},files=files)
        p=self.data/'manifest.json'
        p.write_text(json.dumps(self.manifest))
        self.pin=dict(bytes=p.stat().st_size,sha256=ra.sha(p))
        # Point the code at this fixture manifest instead of the real pinned one.
        for obj in (rr,ri):
            guard=patch.object(obj,'MANIFEST',self.pin)
            guard.start()
            self.addCleanup(guard.stop)

    # Write a gzipped TSV atlas file with a header row.
    def write(self,name,fields,records):
        path=self.data/name
        path.parent.mkdir(parents=True,exist_ok=True)
        with gzip.open(path,'wt',encoding='utf8',newline='') as f:
            writer=csv.writer(f,delimiter='\t')
            writer.writerow(fields)
            writer.writerows(records)

    # Return a fresh copy of the query result so tests can change it safely.
    def record(self):
        return dict(query=['1',123,'A','G'],status='MISSENSE_CONTEXTS',
                    contexts=[json.loads(json.dumps(self.context))],data_access={})

    # Fake download: serve atlas files from the fixture folder and check the URL is pinned.
    def response(self,url,token=None):
        self.assertIn(rr.REVISION+'/'+rr.PREFIX+'/',url)
        name=url.split(rr.PREFIX+'/',1)[1]
        return io.BytesIO((self.data/name).read_bytes())

    # Full CLI run: download the atlas once, then run again offline from the cache.
    def test_remote_clinical_cli_and_offline(self):
        args=['--assembly','GRCh38','--variant','chr1:123:A:G',
              '--clinical-release',str(self.root),'--output-dir',str(self.root/'out')]
        # Replace the clinical panel with a mock that returns our fixed record.
        panel=MagicMock()
        panel.query_many.side_effect=lambda keys: {k:self.record() for k in keys}
        with patch.object(client,'CACHE',self.cache), patch.object(clinical_panel,'ClinicalPanel',return_value=panel), \
             patch.object(rr.net,'response',side_effect=self.response) as fetch, redirect_stdout(io.StringIO()):
            # First run downloads 4 files; the offline run must not download anything.
            client.main(args)
            self.assertEqual(fetch.call_count,4)
            fetch.side_effect=AssertionError('Offline requested network')
            client.main(args+['--offline'])
            self.assertEqual(fetch.call_count,4)
        # Both runs must give the same annotations.
        reports=sorted((self.root/'out').glob('run_*'))
        a,b=[json.loads((p/'results.jsonl').read_text()) for p in reports]
        self.assertEqual(a['contexts'],b['contexts'])
        self.assertEqual(b['data_access']['downloaded_bytes_this_run'],0)
        # Region step must not change the model output or the scores.
        c=b['contexts'][0]
        self.assertEqual(c['model'],self.context['model'])
        self.assertEqual(c['scores'],self.context['scores'])
        # Expected region tags, groups and benchmark keys; the unverified disorder region is excluded.
        self.assertEqual(len(c['region_tags']),5)
        self.assertEqual(c['region_groups'],['BINDING_SITE','DOMAIN','MEMBER_SIGNATURE','TRANSMEMBRANE'])
        groups = {m['region'] for m in c['regional_benchmarks']}
        self.assertTrue({'EXACT:DOMAIN','EXACT:BINDING_SITE','EXACT:TRANSMEMBRANE',
                         'NAMED:WATER_BINDING_SITE','FAMILY:MEMBRANE'} <= groups)
        self.assertNotIn('EXACT:DISORDER', groups)
        # Variant has only 1 of 12 scores, so the partial-score subset is used.
        self.assertEqual({m['mode'] for m in c['regional_benchmarks']}, {'ANY_PARTIAL'})
        self.assertTrue(any(m['low_support'] for m in c['regional_benchmarks']))
        self.assertTrue(all('auroc' not in m for m in c['regional_benchmarks'] if m['low_support']))
        self.assertEqual(b['data_access']['region_atlas_revision'],rr.REVISION)
        # Human-readable summary uses model names, not internal codes.
        text=(reports[-1]/'summary.txt').read_text()
        for t in ('Water transporter','PF00111','Binding site','Transmembrane','Additional unverified overlaps','AUROC','Expanded temporal C cohort'):
            self.assertIn(t,text)
        # CSV output keeps a compact annotation column and hides internal fields.
        with (reports[-1]/'results.csv').open(encoding='utf-8-sig') as f:
            row=next(csv.DictReader(f,delimiter=';'))
        self.assertIn('PF00111', row['region_annotations'])
        self.assertNotIn('region_tags', row)
        self.assertNotIn('region_source_status', row)
        self.assertNotIn('PROVISIONAL', text)
        self.assertIn('Model: Flexible-Score Model', text)
        self.assertIn('Flexible-Score Model (partial scores)', text)
        self.assertNotIn('ANY_SCORE', text)
        self.assertNotIn('ANY_PARTIAL', text)
        self.assertEqual(row['regional_benchmark_mode'], 'Flexible-Score Model (partial scores)')
        # Corrupt a cached atlas file: the next run must fail with a checksum error.
        shard=ra.bucket(self.context['protein_sha256'])
        bad=Path(self.cache)/'region_atlas'/rr.REVISION/f'intervals/{shard}.tsv.gz'
        with bad.open('ab') as f:
            f.write(b'bad')
        with self.assertRaisesRegex(RuntimeError,'checksum mismatch'):
            ri.attach_regions([self.record()],self.cache,True,None,client.Budget(),'ANY_SCORE')

    # Local atlas folder: legacy model, missing score, Complete model and wrong residue.
    def test_local_legacy_and_unscored(self):
        def annotate(record,mode):
            return ri.attach_regions([record],self.cache,True,None,client.Budget(),mode,
                                     self.data)[0]['contexts'][0]
        # Legacy model gets region tags but no clinical benchmark metrics.
        row=annotate(self.record(),None)
        self.assertEqual(row['region_benchmark_status'],'NOT_APPLICABLE_TO_LEGACY_MODEL')
        self.assertEqual(row['regional_benchmarks'],[])
        self.assertEqual(len(row['region_tags']),5)
        # No score for this variant means no benchmark rows.
        r=self.record()
        r['contexts'][0]['model'].update(mode='ALL12',score=None)
        c=annotate(r,'ALL12')
        self.assertEqual(c['region_benchmark_status'],'NO_APPLICABLE_CLINICAL_SCORE')
        self.assertEqual(c['regional_benchmarks'],[])
        # Complete-Score Model uses the ALL12 benchmark subset.
        r=self.record()
        r['contexts'][0]['model'].update(mode='ALL12',threshold=0.41809828134762544)
        c=annotate(r,'ALL12')
        self.assertEqual({m['mode'] for m in c['regional_benchmarks']},{'ALL12'})
        # Wrong reference amino acid at the position must be rejected.
        r=self.record()
        r['contexts'][0]['change']='A5V'
        with self.assertRaisesRegex(ValueError,'residue mismatch'):
            annotate(r,'ANY_SCORE')

    # --legacy CLI run with a mocked engine: region tags yes, clinical metrics no.
    def test_legacy_cli_reports_annotations_without_clinical_metrics(self):
        args=['--assembly','GRCh38','--variant','chr1:123:A:G','--legacy',
              '--offline','--region-atlas',str(self.data),'--output-dir',str(self.root/'legacy')]
        backend=MagicMock()
        backend.query.side_effect=lambda k:self.record()
        backend.provenance.return_value={}
        engine=MagicMock()
        engine.__enter__.return_value=backend
        with patch.object(client, 'Client', return_value=engine), redirect_stdout(io.StringIO()):
            client.main(args)
        # Read the JSON result written by the run.
        file=next((self.root/'legacy').glob('run_*/results.jsonl'))
        c=json.loads(file.read_text())['contexts'][0]
        self.assertEqual(c['model']['mode'],'LEGACY')
        self.assertEqual(c['model']['score'],0.55)
        self.assertEqual(len(c['region_tags']),5)
        self.assertEqual(c['region_benchmark_status'],'NOT_APPLICABLE_TO_LEGACY_MODEL')
        self.assertEqual(c['regional_benchmarks'],[])

    # Offline with an empty cache fails; disabled=True (the --no-regions option) skips the step without network.
    def test_no_cache_and_explicit_disable(self):
        with patch.object(rr.net,'response',side_effect=AssertionError('Network called')):
            with self.assertRaisesRegex(RuntimeError,'Offline'):
                ri.attach_regions([self.record()],self.cache,True,None,client.Budget(),'ANY_SCORE')
            r=ri.attach_regions([self.record()],self.cache,True,None,client.Budget(),'ANY_SCORE',disabled=True)[0]
            self.assertEqual(r['contexts'][0]['region_detail_status'],'DISABLED_BY_USER')
            self.assertNotIn('region_tags',r['contexts'][0])


if __name__ == '__main__':
    unittest.main()
