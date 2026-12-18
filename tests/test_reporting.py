import csv
import json
from pathlib import Path
import tempfile
import unittest
from src.variant_scorer.reporting import write_reports

class ReportingTests(unittest.TestCase):
    def test_complete_and_missing_contexts(self):
        # Build sample variant records covering a missense/synonymous record, a ref mismatch hold, and formula-like input
        row = {
            'query': ['11', 1, 'T', 'A'],
            'status': 'MISSENSE_CONTEXTS',
            'contexts': [
                {
                    'gene': 'HBB',
                    'change': 'E7V',
                    'consequence': 'missense',
                    'scores': {
                        'RaSP': {
                            'score': -0.12345678912345678,
                            'status': 'FINITE',
                        }
                    },
                    'model': {
                        'score': 0.09,
                        'status': 'SCORED_RESEARCH_ONLY',
                        'available_features': 1,
                        'missing_features': ['PROVEAN'],
                        'classification': 'B_LB_LIKE',
                    },
                },
                {'gene': 'HBB', 'consequence': 'synonymous'},
            ],
        }
        records = [
            row,
            {
                'query': ['11', 2, 'T', 'C'],
                'status': 'HOLD_REF_MISMATCH',
                'contexts': [],
            },
            {'input': '=1+1', 'status': 'UNSUPPORTED_INPUT', 'reason': 'invalid'},
        ]

        with tempfile.TemporaryDirectory() as d:
            # Generate reports from a record stream and verify returned summary counts
            folder, counts = write_reports(iter(records), ('RaSP', 'PROVEAN'), d)
            self.assertEqual(
                counts,
                dict(
                    queries=3,
                    missense_contexts=1,
                    scored_contexts=1,
                    csv_rows=4,
                ),
            )
            # Verify JSONL preserves every input record verbatim
            self.assertEqual(
                [
                    json.loads(s)
                    for s in (folder / 'results.jsonl').read_text().splitlines()
                ],
                records,
            )

            # Parse semicolon-delimited UTF-8 BOM CSV and check score formatting, missing values, and omitted columns
            with (folder / 'results.csv').open(
                encoding='utf-8-sig', newline=''
            ) as f:
                rows = list(csv.DictReader(f, delimiter=';'))
            self.assertEqual(
                float(rows[0]['RaSP']),
                row['contexts'][0]['scores']['RaSP']['score'],
            )
            self.assertEqual(rows[0]['PROVEAN'], 'Missing')
            self.assertNotIn('RaSP_status', rows[0])
            self.assertNotIn('warning', rows[0])
            self.assertEqual(rows[0]['classification'], 'B/LB (binary group)')

            # Ensure internal/research status tags are filtered out of summary.txt while key details remain
            text = (folder / 'summary.txt').read_text(encoding='utf-8')
            for label in ('FINITE', 'RESEARCH_ONLY', 'Research use only'):
                self.assertNotIn(label, text)
            self.assertIn('Missing', text)

            # Check non-missense/unsupported rows, CSV formula injection escaping, and summary context details
            self.assertEqual(rows[2]['query_status'], 'HOLD_REF_MISMATCH')
            self.assertEqual(rows[3]['input'], "'=1+1")
            self.assertIn(
                'E7V', (folder / 'summary.txt').read_text(encoding='utf-8')
            )

            # Confirm repeated runs write to a distinct output folder rather than overwriting
            second, _ = write_reports(records, ('RaSP', 'PROVEAN'), d)
            self.assertNotEqual(folder, second)

    def test_failure_no_completed_output(self):
        # Simulate a generator that yields one record before raising mid-stream
        def broken():
            yield {'status': 'HOLD', 'contexts': []}
            raise RuntimeError('failed')

        with tempfile.TemporaryDirectory() as d:
            # Verify exceptions propagate and no partial/completed output artifacts remain
            with self.assertRaises(RuntimeError):
                write_reports(broken(), ('RaSP',), d)
            self.assertEqual(list(Path(d).iterdir()), [])


if __name__ == '__main__':
    unittest.main()

