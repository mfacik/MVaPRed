"""Check the new taxonomy and the actual frozen benchmark assets."""
import unittest

from src.variant_scorer.regional_benchmarks import (
    extended_metrics, metrics_for, region_keys, native_metrics,
)


# Tests that use the real frozen benchmark files in models/clinical.
class RegionalBenchmarkTests(unittest.TestCase):
    # Benchmark file loads, matches the model hash and has the expected row counts.
    def test_frozen_metrics_and_expanded_counts(self):
        data = extended_metrics()
        self.assertEqual(data['old_exact_rows_reproduced'], 90)
        # Flexible model with only 4 of 12 scores uses the partial-score subset.
        rows = metrics_for({'EXACT:DOMAIN'}, dict(
            mode='ANY_SCORE', available_features=4, threshold=0.3216067396538987))
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(r['mode'] == 'ANY_PARTIAL' for r in rows))
        self.assertTrue(all(r['benchmark_subset_name'] == 'Flexible-Score Model (partial scores)' for r in rows))
        self.assertEqual(len(native_metrics()), 511)

    # A binding site with a matching ligand qualifier adds a named ligand key.
    def test_verified_ligand_and_overlapping_groups(self):
        tag = dict(category='BINDING_SITE', native_name='BINDING',
                   native_group='UniProt:BINDING', verification='VERIFIED_NATIVE',
                   start1=225, end1=225,
                   provenance=[dict(source='UniProt', native_locator='native:17',
                                    native_accession='P12345', sequence_sha256='a'*64)])
        result = dict(verified_categories=['BINDING_SITE','TRANSMEMBRANE'], tags=[tag])
        # Supplement row keyed by (locator, accession, sequence hash, start, end).
        key = ('native:17','P12345','a'*64,225,225)
        rows = {key: [dict(tag='ATP_BINDING_SITE', ligands=['ATP'],ligand_ids=['ChEBI:15422'])]}
        keys = region_keys(result, rows)
        self.assertTrue({'NAMED:ATP_BINDING_SITE','EXACT:TRANSMEMBRANE',
                         'FAMILY:MEMBRANE'} <= keys)
        self.assertEqual(tag['ligand_status'], 'VERIFIED_NATIVE_QUALIFIER')
        # If the sequence hash differs, the qualifier must not match.
        tag['provenance'][0]['sequence_sha256'] = 'b'*64
        self.assertNotIn('NAMED:ATP_BINDING_SITE', region_keys(result, rows))
        self.assertEqual(tag['ligand_status'], 'QUALIFIER_NOT_IN_SUPPLEMENT')

    # Unverified (provisional) regions never get benchmark metrics.
    def test_provisional_annotation_cannot_attach_benchmark(self):
        tag = dict(category='DOMAIN', native_name='Kinase',
                   native_group='InterPro:IPR000001', verification='PROVISIONAL')
        self.assertEqual(region_keys(dict(verified_categories=[], tags=[tag])), set())

    # Groups with too few variants are listed, but without AUROC or other metrics.
    def test_empty_named_groups_are_not_performance(self):
        rows = metrics_for({'NAMED:RNA_BINDING_SITE'}, dict(
            mode='ALL12', available_features=12, threshold=0.41809828134762544))
        self.assertTrue(rows)
        for row in rows:
            if row['support'] != 'REPORTABLE':
                self.assertNotIn('auroc', row)


if __name__ == '__main__':
    unittest.main()
