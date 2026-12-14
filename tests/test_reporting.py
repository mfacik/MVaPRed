import csv
import json
from pathlib import Path
import tempfile
import unittest
from src.variant_scorer.reporting import write_reports


class ReportingTests(unittest.TestCase):
    def test_complete_and_missing_contexts(self):
        row = {'query': ['11', 1, 'T', 'A'], 'status': 'MISSENSE_CONTEXTS',
               'contexts': [{'gene': 'HBB', 'change': 'E7V', 'consequence': 'missense',
                             'scores': {'RaSP': {'score': -0.12345678912345678, 'status': 'FINITE'}},
                             'model': {'score': 0.09, 'status': 'SCORED_RESEARCH_ONLY', 'available_features': 1,
                                       'missing_features': ['PROVEAN'], 'classification': 'B_LB_LIKE'}},
                            {'gene': 'HBB', 'consequence': 'synonymous'}]}
        records = [row, {'query': ['11', 2, 'T', 'C'], 'status': 'HOLD_REF_MISMATCH', 'contexts': []},
                   {'input': '=1+1', 'status': 'UNSUPPORTED_INPUT', 'reason': 'invalid'}]
        with tempfile.TemporaryDirectory() as d:
            folder, counts = write_reports(iter(records), ('RaSP', 'PROVEAN'), d)
            self.assertEqual(counts, dict(queries=3, missense_contexts=1, scored_contexts=1, csv_rows=4))
            self.assertEqual([json.loads(s) for s in (folder/'results.jsonl').read_text().splitlines()], records)
            with (folder/'results.csv').open(encoding='utf-8-sig', newline='') as f:
                rows = list(csv.DictReader(f, delimiter=';'))
            self.assertEqual(float(rows[0]['RaSP']), row['contexts'][0]['scores']['RaSP']['score'])
            self.assertEqual(rows[0]['PROVEAN'], 'Missing')
            self.assertNotIn('RaSP_status', rows[0])
            self.assertNotIn('warning', rows[0])
            self.assertEqual(rows[0]['classification'], 'Benign-like')
            text = (folder/'summary.txt').read_text(encoding='utf-8')
            for label in ('FINITE', 'RESEARCH_ONLY', 'Research use only'):
                self.assertNotIn(label, text)
            self.assertIn('Missing', text)
            self.assertEqual(rows[2]['query_status'], 'HOLD_REF_MISMATCH')
            self.assertEqual(rows[3]['input'], "'=1+1")
            self.assertIn('E7V', (folder/'summary.txt').read_text(encoding='utf-8'))
            second, _ = write_reports(records, ('RaSP', 'PROVEAN'), d)
            self.assertNotEqual(folder, second)
    def test_failure_no_completed_output(self):
        def broken():
            yield {'status': 'HOLD', 'contexts': []}
            raise RuntimeError('failed')
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(RuntimeError): write_reports(broken(), ('RaSP',), d)
            self.assertEqual(list(Path(d).iterdir()), [])

if __name__ == '__main__': unittest.main()
