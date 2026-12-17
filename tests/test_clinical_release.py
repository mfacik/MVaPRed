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

from src.variant_scorer import clinical_panel as panel, client
from src.variant_scorer.clinical_model import ScoreContext
from src.variant_scorer.evidence import Evidence
from src.variant_scorer.reporting import write_reports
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

    def test_benchmark_info(self):
        with redirect_stdout(io.StringIO()) as stdout:
            client.main(['--benchmark-info'])
        metrics = json.loads(stdout.getvalue())
        self.assertEqual(len(metrics['primary_binary_metrics']), 4)
        self.assertEqual(metrics['models'], panel.MODEL_SHA)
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
                   region_groups_json='["DOMAIN"]', all12_native_accepted='0')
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
            self.assertEqual(ctx['model']['available_features'], 11)
            self.assertEqual(ctx['model']['score'] is not None, mode == 'ANY_SCORE')
            self.assertEqual(ctx['model']['missing_features'], ['GEMME'])
            folder, _ = write_reports(got.values(), FEATURES, self.root/'results')
            with (folder/'results.csv').open(encoding='utf-8-sig') as f:
                row = next(r for r in csv.DictReader(f, delimiter=';') if r['position_1based'] == '123')
            self.assertEqual(row['model_mode'], mode)
            self.assertEqual(row['GEMME'], 'Missing')
            self.assertEqual(row['protein_position'], '42')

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
            client.main(['--assembly', 'GRCh38', '--offline', '--clinical-release', str(self.root),
                         '--variant', 'chr1:123:A:G', '--output-dir', str(self.root/'cli')])
        report = next((self.root/'cli').glob('run_*/results.jsonl'))
        self.assertEqual(json.loads(report.read_text())['data_access']['model_mode'], 'ANY_SCORE')


if __name__ == '__main__':
    unittest.main()
