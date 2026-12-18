"""Check frozen-model parity, clinical panel lookup, and report provenance."""
import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

import numpy as np
from scipy.special import expit

from src.variant_scorer import clinical_panel as panel, client, clinical_remote
from src.variant_scorer.adaptive_evidence import AdaptiveEvidence
from src.variant_scorer.clinical_model import ScoreContext
from src.variant_scorer.evidence import Evidence
from src.variant_scorer.reporting import write_reports
from src.variant_scorer.model_names import model_name
from src.variant_scorer.mvapred_cli_v1 import FEATURES


class ClinicalModelTests(unittest.TestCase):
    def engine(self, mode):
        model = panel.read_pinned(panel.ASSETS / f'model_{mode}.json', panel.MODEL_SHA[mode])
        return ScoreContext(model, panel.ASSETS / 'evidence_profile.json')

    def test_frozen_model_formula(self):
        # Independent numerical implementation of the frozen model formula.
        for mode in panel.MODES:
            engine = self.engine(mode)
            model = engine.model
            pp = model['preprocess']
            values = dict(zip(model['features'], pp['median']))
            x = np.array([list(values.values())])
            if pp['indicators']:
                x = np.column_stack((x, np.zeros_like(x)))
            z = (x - pp['mean']) / pp['scale']
            raw = float(np.clip(expit(np.r_[1, z[0]] @ model['coefficients']), 1e-8, 1-1e-8))
            a, b, c = model['beta']
            expected = float(np.clip(expit(a*np.log(raw)-b*np.log1p(-raw)+c), 1e-8, 1-1e-8))
            self.assertAlmostEqual(engine.score(values)['model_score'], expected, places=13)
            values[model['features'][0]] = None
            self.assertEqual(engine.score(values)['model_score'] is not None, mode == 'ANY_SCORE')
            self.assertIsNone(engine.score(dict.fromkeys(model['features']))['model_score'])

    def test_evidence_boundaries_and_model_guard(self):
        for mode in panel.MODES:
            engine = self.engine(mode)
            self.assertEqual(engine.evidence.annotate(0.01)['evidence'], 'BENIGN_SUPPORTING')
            self.assertEqual(engine.evidence.annotate(0.90)['evidence'], 'PATHOGENIC_STRONG')
            self.assertEqual(engine.evidence.annotate(0.99)['evidence'], 'NO_EVIDENCE_LOW_SUPPORT')
            self.assertEqual(engine.evidence.annotate(1.00)['evidence'], 'NO_EVIDENCE_LOW_SUPPORT')
            self.assertEqual(engine.evidence.annotate(None)['evidence'], 'NOT_EVALUATED')
            engine.model['coefficients'][0] += .01
            with self.assertRaises(ValueError):
                Evidence(engine.model, panel.ASSETS / 'evidence_profile.json')

    def test_adaptive_high_tail_and_unresolved(self):
        for mode in panel.MODES:
            model = panel.read_pinned(panel.ASSETS / f'model_{mode}.json', panel.MODEL_SHA[mode])
            ev = AdaptiveEvidence(model, panel.ASSETS / 'adaptive_evidence_profile.json')
            high = ev.annotate(.995)
            self.assertEqual(high['evidence'], 'PATHOGENIC_STRONG')
            self.assertTrue(high['evidence_extrapolation'])
            self.assertGreater(high['evidence_support_count'], 50)
            self.assertEqual(high['evidence_interpretation'], 'POOLED_EVIDENCE_OUTSIDE_OBSERVED_RANGE')
            mid = ev.annotate(.15)
            self.assertEqual(mid['evidence_interpretation'], 'UNRESOLVED_BELOW_SUPPORTING_THRESHOLD')
            self.assertEqual(mid['binary_prediction'], 'B_LB')
            self.assertIsNone(ev.annotate(None)['binary_prediction'])

    def test_benchmark_info(self):
        with redirect_stdout(io.StringIO()) as stdout:
            client.main(['--benchmark-info'])
        metrics = json.loads(stdout.getvalue())
        self.assertEqual(len(metrics['primary_binary_metrics']), 4)
        self.assertEqual(metrics['models'], panel.MODEL_SHA)
        self.assertEqual(metrics['model_names']['ANY_SCORE'], 'Flexible-Score Model')
        self.assertEqual(len(metrics['regional_metrics']['rows']), 90)


class ClinicalPanelTests(unittest.TestCase):
    def setUp(self):
        # All fixture variants and score values are synthetic; only the frozen
        # Ridge/profile artifacts are real. Patch pins to the fixture hashes.
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.key = ('1', 123, 'A', 'G')
        self.no_mane = ('1', 124, 'A', 'G')
        self.outside = ('1', 125, 'A', 'G')
        row = dict(chr='1', pos='123', ref='A', alt='G', tx_index='0',
                   transcript_version='ENST00000000001.1', protein_version='ENSP00000000001.1',
                   protein_sha256='a'*64, gene_version='ENSG00000000001.1',
                   protein_pos='42', wt='A', mut='V', exon_number='2',
                   label='P', review_stars_min='3', mane_crossrefs_json='[["NM_000001.1","NP_000001.1","MANE Select"]]',
                   uniprot_crossrefs_json='[["P12345","P12345-1","TEST_HUMAN","Test protein"]]',
                   region_groups_json='["DOMAIN"]',
                   region_candidate_groups_json='["mobidb:MOBIDB_PREDICTION_NATIVE_INTERVAL:DISORDER"]',
                   region_source_status_json='{"UniProt":"POSITION_OVERLAP","InterPro":"NO_MATCHED_NATIVE_INTERVALS"}',
                   all12_native_accepted='0')
        row.update({f: '0.1' for f in FEATURES})
        row['GEMME'] = ''
        self.write('clinical_scores/chr1.tsv.gz', [row])
        self.write('clinical_allele_coverage.tsv.gz', [
            dict(chr='1', pos='123', ref='A', alt='G', mane_state='HAS_MANE_CONTEXT'),
            dict(chr='1', pos='124', ref='A', alt='G', mane_state='HOLD_NO_EXACT_MANE_CONTEXT'),
        ])
        files = {}
        for name in ('clinical_scores/chr1.tsv.gz', 'clinical_allele_coverage.tsv.gz'):
            path = self.root / name
            files[name] = {'bytes': path.stat().st_size, 'sha256': panel.digest(path)}
        source = dict(source_job='fixture', counts={}, files=[
            dict(path='data/candidate/'+name, **rec) for name, rec in files.items()])
        (self.root/'manifest.json').write_text(json.dumps(
            dict(source_job='fixture', counts={}, assembly='GRCh38', files=files)))
        original = panel.read_pinned

        def fixture_pins(path, sha):
            return source if path.name == 'source_manifest.json' else original(path, sha)
        guard = patch.object(panel, 'read_pinned', side_effect=fixture_pins)
        guard.start()
        self.addCleanup(guard.stop)

    def write(self, name, records):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(path, 'wt', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, records[0].keys(), delimiter='\t')
            writer.writeheader()
            writer.writerows(records)

    def test_query_and_missing_data(self):
        keys = [self.key, self.no_mane, self.outside]
        for mode in panel.MODES:
            got = panel.ClinicalPanel(self.root, mode).query_many(keys)
            self.assertEqual(got[self.no_mane]['status'], 'HOLD_NO_EXACT_MANE_CONTEXT')
            self.assertEqual(got[self.outside]['status'], 'HOLD_OUTSIDE_CLINICAL_PANEL')
            ctx = got[self.key]['contexts'][0]
            self.assertNotIn('label', ctx)
            self.assertEqual(ctx['region_groups'], ['DOMAIN'])
            self.assertEqual(ctx['region_annotation_status'], 'VERIFIED_NATIVE_OVERLAP')
            self.assertEqual(ctx['region_candidate_groups'], ['mobidb:MOBIDB_PREDICTION_NATIVE_INTERVAL:DISORDER'])
            self.assertEqual(ctx['region_source_status']['InterPro'], 'NO_MATCHED_NATIVE_INTERVALS')
            self.assertEqual(ctx['model']['available_features'], 11)
            self.assertEqual(ctx['model']['score'] is not None, mode == 'ANY_SCORE')
            self.assertEqual(ctx['model']['missing_features'], ['GEMME'])
            folder, _ = write_reports(got.values(), FEATURES, self.root/'results')
            with (folder/'results.csv').open(encoding='utf-8-sig') as f:
                row = next(r for r in csv.DictReader(f, delimiter=';') if r['position_1based'] == '123')
            self.assertEqual(row['model_mode'], model_name(mode))
            self.assertEqual(row['GEMME'], 'Missing')
            self.assertEqual(row['protein_position'], '42')
            self.assertEqual(row['region_annotation_status'], 'VERIFIED_NATIVE_OVERLAP')
            self.assertNotIn('region_candidate_groups', row)
            self.assertNotIn('region_source_status', row)
            self.assertIn('Panel region categories: DOMAIN', (folder/'summary.txt').read_text())

    def test_region_no_overlap_and_provisional(self):
        cp = panel.ClinicalPanel(self.root)
        row = next(panel.rows(cp.file('clinical_scores/chr1.tsv.gz')))
        row['region_groups_json'] = '[]'
        got = cp.context(row)
        self.assertEqual(got['region_annotation_status'], 'CANDIDATE_ONLY')
        row['region_candidate_groups_json'] = '[]'
        got = cp.context(row)
        self.assertEqual(got['region_annotation_status'], 'NO_REPORTED_POSITION_OVERLAP')
        row['region_source_status_json'] = '[]'
        with self.assertRaisesRegex(ValueError, 'Invalid region source status'):
            cp.context(row)

    def test_corrupt_file_rejected(self):
        with (self.root/'clinical_scores/chr1.tsv.gz').open('ab') as f:
            f.write(b'corrupt')
        with self.assertRaisesRegex(ValueError, 'checksum mismatch'):
            panel.ClinicalPanel(self.root).query_many([self.key])

    def test_clinical_cli_offline(self):
        # Exercise the real report writing path while prohibiting all remote retrieval.
        with patch.object(client, 'Client', side_effect=AssertionError('Legacy remote store called')), \
             patch.object(client.net, 'response', side_effect=AssertionError('Network called')), \
             redirect_stdout(io.StringIO()):
            client.main(['--assembly', 'GRCh38', '--no-regions', '--offline', '--clinical-release', str(self.root),
                         '--variant', 'chr1:123:A:G', '--output-dir', str(self.root/'cli')])
        report = next((self.root/'cli').glob('run_*/results.jsonl'))
        record = json.loads(report.read_text())
        self.assertEqual(record['data_access']['model_mode'], 'ANY_SCORE')
        self.assertEqual(record['data_access']['model_name'], 'Flexible-Score Model')
        model = record['contexts'][0]['model']
        from src.variant_scorer.score_scale import normalized_score
        self.assertEqual(model['normalized_score'], normalized_score(model['score']))
        self.assertEqual(model['normalized_threshold'], normalized_score(model['threshold']))
        with (report.parent/'results.csv').open(encoding='utf-8-sig') as f:
            row = next(csv.DictReader(f, delimiter=';'))
        self.assertEqual(float(row['normalized_score']), model['normalized_score'])
        self.assertEqual(float(row['model_score']), model['score'])
        text = (report.parent/'summary.txt').read_text(encoding='utf-8')
        self.assertIn('MVaPRed score (0–100):', text)
        self.assertIn('Calibrated score (0–1):', text)
        self.assertIn('Model: Flexible-Score Model', text)
        self.assertNotIn('ANY_SCORE', text)
        self.assertEqual(row['model_mode'], 'Flexible-Score Model')
        self.assertEqual(model['model_name'], 'Flexible-Score Model')


    def test_model_names_and_aliases(self):
        for option, old in (('flexible', 'ANY_SCORE'), ('complete', 'ALL12')):
            # No changes to the underlying scores or checksum-pinned model.
            first = panel.ClinicalPanel(self.root, option)
            second = panel.ClinicalPanel(self.root, old)
            self.assertEqual(first.model, second.model)
            self.assertEqual(first.query_many([self.key]), second.query_many([self.key]))
            for alias in (option, old):
                with redirect_stdout(io.StringIO()):
                    client.main(['--assembly', 'GRCh38', '--no-regions', '--offline',
                                 '--clinical-release', str(self.root), '--model-mode', alias,
                                 '--variant', 'chr1:123:A:G', '--output-dir', str(self.root/alias)])
                out = next((self.root/alias).glob('run_*/results.jsonl'))
                model = json.loads(out.read_text())['contexts'][0]['model']
                self.assertEqual(model['mode'], old)
                self.assertEqual(model['model_name'], model_name(old))
                self.assertIn('Model: ' + model_name(old),
                              (out.parent/'summary.txt').read_text(encoding='utf-8'))
        with self.assertRaises(ValueError):
            panel.ClinicalPanel(self.root, 'undefined')

    def test_default_remote_and_offline_replay(self):
        # Route the default CLI through actual cache/download code with a
        # synthetic manifest and pinned fixture bytes, not the legacy client.
        with tempfile.TemporaryDirectory(dir='.') as temp:
            cache=Path(temp).resolve().relative_to(Path.cwd())
            manifest=self.root/'manifest.json'
            meta={'bytes': manifest.stat().st_size, 'sha256': panel.digest(manifest)}
            def response(url, token=None):
                name=url.split(clinical_remote.PREFIX+'/',1)[1]
                return io.BytesIO((self.root/name).read_bytes())
            common=['--assembly','GRCh38','--no-regions','--variant','chr1:123:A:G','--output-dir',str(self.root/'remote')]
            with patch.object(client,'CACHE',cache), patch.object(clinical_remote,'MANIFEST',meta), \
                 patch.object(client,'Client',side_effect=AssertionError('Legacy called')), \
                 patch.object(client.net,'response',side_effect=response) as fetch, redirect_stdout(io.StringIO()):
                client.main(common)
                self.assertEqual(fetch.call_count,3)
                fetch.side_effect=AssertionError('Offline network called')
                client.main(common+['--offline'])
            reports=sorted((self.root/'remote').glob('run_*/results.jsonl'))
            self.assertEqual(len(reports),2)
            a,b=(json.loads(p.read_text()) for p in reports)
            self.assertEqual(a['contexts'],b['contexts'])
            self.assertEqual(a['data_access']['clinical_revision'],clinical_remote.REVISION)
            self.assertEqual(b['data_access']['downloaded_bytes_this_run'],0)


if __name__ == '__main__':
    unittest.main()
