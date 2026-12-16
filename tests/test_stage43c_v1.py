import tempfile
import unittest
from pathlib import Path
from src.variant_scorer import mvapred_cli_v1 as c
from src.variant_scorer.audit import stage43c_v1 as a


class Tests(unittest.TestCase):
    def test_parse(self):
        # Normalize chromosome prefix, lowercase bases, and 1-based position into a standard tuple
        self.assertEqual(c.parse_variant('chrX:20:a:g'), ('X', 20, 'A', 'G'))

    def test_invalid(self):
        # Reject zero/negative positions, identical alleles, multi-base alleles, invalid chromosomes, and out-of-range coords
        for x in (
            'chr1:0:A:G',
            '1:1:A:A',
            '1:1:AA:G',
            '23:1:A:G',
            '1:999999999:A:G',
            'MT:1:A:G',
        ):
            with self.assertRaises(ValueError):
                c.parse_variant(x)

    def test_vcf(self):
        # Parse a VCF v4.2 file and split multi-allelic ALT entries into individual variant keys
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'x.vcf'
            p.write_text(
                '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1\t.\tA\tC,G\t.\t.\t.\n'
            )
            self.assertEqual(list(c.vcf_keys(p)), ['1:1:A:C', '1:1:A:G'])

    def test_vcf_old(self):
        # Reject VCF files declaring an unsupported genome build such as GRCh37
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'x.vcf'
            p.write_text('##fileformat=VCFv4.2\n##reference=GRCh37\n')
            with self.assertRaises(ValueError):
                list(c.vcf_keys(p))

    def test_intervals(self):
        # Check overlapping genomic interval queries per chromosome and position, including out-of-bounds cases
        x = c.Intervals({
            'a': {'chrom': '1', 'segments': [(1, 100, 0, 1, 0)]},
            'b': {'chrom': '1', 'segments': [(20, 30, 0, 1, 0)]},
            'c': {'chrom': '1', 'segments': [(40, 60, 0, 1, 0)]},
        })
        self.assertEqual([p for p, _ in x.find('1', 50)], ['a', 'c'])
        self.assertEqual(x.find('1', 101), [])
        self.assertEqual(x.find('2', 1), [])

    def test_native(self):
        # Verify empty native score lists, identical duplicate scores, and conflicting native score holds
        self.assertIsNone(c.unique_native([])['score'])
        self.assertEqual(
            c.unique_native([{'score': 1.0}, {'score': 1.0}])['score'], 1.0
        )
        self.assertEqual(
            c.unique_native([{'score': 1.0}, {'score': 2.0}])['status'],
            'MULTIPLE_NATIVE_VALUES_HOLD',
        )

    def test_same(self):
        # Verify audit comparison helper for None values, near-equal floats within tolerance, and distinct values
        self.assertTrue(a.same(None, None))
        self.assertFalse(a.same(None, 0.0))
        self.assertTrue(a.same(1.0, 1.0 + 1e-13))
        self.assertFalse(a.same(1.0, 2.0))

    def test_ref_mismatch(self):
        # Check HOLD_REF_MISMATCH on mismatched reference base and OUTSIDE_VALIDATED_MANE_CDS beyond CDS range
        e = c.Engine.__new__(c.Engine)
        e.refs = {
            'p': {
                'chrom': '1',
                'strand': '+',
                'cds_sequence': 'ATG',
                'segments': [(1, 3, 0, 1, 0)],
            }
        }
        e.intervals = c.Intervals(e.refs)
        self.assertEqual(
            e.query(('1', 1, 'C', 'G'))['status'], 'HOLD_REF_MISMATCH'
        )
        self.assertEqual(
            e.query(('1', 4, 'C', 'G'))['status'],
            'OUTSIDE_VALIDATED_MANE_CDS',
        )

    def test_minus_ref(self):
        # Verify reference allele validation on minus-strand transcripts
        e = c.Engine.__new__(c.Engine)
        e.refs = {
            'p': {
                'chrom': '1',
                'strand': '-',
                'cds_sequence': 'ATG',
                'segments': [(1, 3, 0, 1, 0)],
            }
        }
        e.intervals = c.Intervals(e.refs)
        self.assertEqual(
            e.query(('1', 3, 'A', 'C'))['status'], 'HOLD_REF_MISMATCH'
        )

    def test_full_query_synthetic(self):
        import numpy as np
        from hashlib import sha256
        from types import SimpleNamespace
        from unittest.mock import patch

        # GAA -> GCA, E1A, plus strand. Use arrays in the actual local schema.
        ref = dict(
            chrom='1',
            strand='+',
            cds_sequence='GAA',
            segments=[(10, 12, 0, 1, 0)],
            offsets=[0],
            protein_length='1',
            refseq_protein='NP_1.1',
            refseq_transcript='NM_1.1',
            ensembl_protein='ENSP1.1',
            ensembl_transcript='ENST1.1',
            role='MANE Select',
            gene='G',
            gene_id='1',
            hgnc='HGNC:1',
            protein_sha256=sha256(b'E').hexdigest(),
            cds_sha256=sha256(b'GAA').hexdigest(),
        )

        # Construct a synthetic Engine with reference, index metadata, feature roots, and ridge model config
        e = c.Engine.__new__(c.Engine)
        e.refs = {'NP_1.1': ref}
        e.intervals = c.Intervals(e.refs)
        e.roots = {f: Path(f) for f in ('protein', 'genomic', 'provean')}
        e.protein = {
            f: {
                ref['protein_sha256']: [
                    dict(
                        length='1',
                        row_offset='0',
                        shard='scores_00000.npz',
                        native_key_json='{"source_id":"S"}',
                    )
                ]
            }
            for f in c.FEATURES[:4]
        }
        e.model = dict(
            schema='mvapred-ridge-v1',
            features=list(c.FEATURES),
            median=[0.0] * 12,
            raw_weights=[0.1] * 24,
            raw_intercept=0.0,
            beta_weights=[0.0, 1.0, 1.0],
            epsilon=1e-8,
            threshold=0.5,
        )

        # Populate synthetic protein, substitution matrix, PROVEAN, and genomic arrays
        z = np.full((1, 20), np.nan)
        z[0, c.AA.index('A')] = 0.5
        mat = np.zeros((20, 20))
        mat[c.AA.index('E'), c.AA.index('A')] = 0.2
        ps = np.full((3, 4), np.nan)
        ps[1, c.DNA.index('C')] = -2.0
        st = np.zeros((3, 4), np.uint8)
        st[1, c.DNA.index('C')] = 1

        def arrays(path):
            # Mock array loading by matching feature path prefix or feature name
            p = Path(path).as_posix()
            if p.startswith('protein/DeMaSk'):
                return {'scores': mat}
            if p.startswith('protein/'):
                return {'scores': z}
            if p.startswith('provean/'):
                return dict(
                    refseq_protein=np.array(['NP_1.1']),
                    refseq_transcript=np.array(['NM_1.1']),
                    cds_sha256=np.array([ref['cds_sha256']]),
                    protein_sha256=np.array([ref['protein_sha256']]),
                    row_offsets=np.array([0, 3]),
                    states=st,
                    scores=ps,
                )
            v = (
                np.array([[np.nan, 0.1, np.nan, np.nan]])
                if 'GPN_Star' in p
                else np.array([0.4])
            )
            return dict(
                positions_0based=np.array([10]),
                ref_index=np.array([0]),
                eligible_packbits=np.array([64], np.uint8),
                scores=v,
            )

        e.arrays = arrays

        # Simulate a RaSP source conflict and verify 11/12 available features and missing_features list
        e.rasp = SimpleNamespace(
            query=lambda *x: dict(
                score=None, status='HOLD_SOURCE_CONFLICT', sources=[]
            )
        )
        x = e.query(('1', 11, 'A', 'C'))['contexts'][0]
        self.assertEqual(x['change'], 'E1A')
        self.assertEqual(x['scores']['PROVEAN']['score'], -2.0)
        self.assertEqual(x['scores']['RaSP']['status'], 'HOLD_SOURCE_CONFLICT')
        self.assertEqual(x['model']['missing_features'], ['RaSP'])
        self.assertEqual(x['model']['available_features'], 11)

        # Resolve RaSP with a valid candidate score and confirm all 12 features are available
        e.rasp = SimpleNamespace(
            query=lambda *x: dict(
                score=0.3, status='VERIFIED_NATIVE_CANDIDATE', sources=[]
            )
        )
        self.assertEqual(
            e.query(('1', 11, 'A', 'C'))['contexts'][0]['model'][
                'available_features'
            ],
            12,
        )

        # Drop ThermoMPNN index entries and verify it is reported as missing
        e.protein['ThermoMPNN'] = {}
        x = e.query(('1', 11, 'A', 'C'))['contexts'][0]
        self.assertEqual(x['model']['missing_features'], ['ThermoMPNN'])

        # Mark RaSP missing as well and verify both missing features are listed
        e.rasp = SimpleNamespace(
            query=lambda *x: dict(score=None, status='MISSING', sources=[])
        )
        self.assertEqual(
            e.query(('1', 11, 'A', 'C'))['contexts'][0]['model'][
                'missing_features'
            ],
            ['ThermoMPNN', 'RaSP'],
        )
