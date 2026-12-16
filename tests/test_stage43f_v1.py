import gzip
import hashlib
import json
import tempfile
import unittest
import zipfile
from pathlib import Path
from src.variant_scorer.rasp_portable_v1 import compact_member, PortableLookup
from src.variant_scorer.rasp_lookup_v1 import sha, Lookup, fingerprint
from src.variant_scorer.audit.stage32i_rasp import HEAD

class PortableTests(unittest.TestCase):
    def setUp(self):
        # Create a temporary workspace and build a synthetic raw RaSP zip archive and legacy catalog
        self.t = tempfile.TemporaryDirectory()
        self.root = Path(self.t.name).resolve()
        self.archive = self.root / 'raw.zip'
        self.seq = 'AC'
        self.meta = {
            'member': 'x.csv',
            'accession': 'P12345',
            'fragment': '1',
            'sequence_length': '2',
            'source_origin1': '1',
            'mane_offset0': '0',
            'source_sequence_sha256': hashlib.sha256(b'AC').hexdigest(),
            'historical_status': 'HISTORICAL_EXACT_FULL_CORROBORATED',
            'mapping': 'CURRENT_GENE_EXACT_FULL',
        }
        raw = (
            ','.join(HEAD) + '\n'
            'P12345,AF-P12345-F1-model_v2,A,AC,A1C,0,0,0.5,1.00000000000000001,0\n'
            'P12345,AF-P12345-F1-model_v2,A,AC,C2A,0,0,0.5,-0.25,0\n'
        )
        with zipfile.ZipFile(self.archive, 'w') as z:
            z.writestr('x.csv', raw)

        rec = {
            'P': {
                'sha256': hashlib.sha256(b'AC').hexdigest(),
                'members': [self.meta],
            }
        }
        self.cat = self.root / 'old.gz'
        with gzip.open(self.cat, 'wt') as f:
            json.dump(
                dict(
                    schema='mvapred-rasp-catalog-v1',
                    archive_fingerprint=fingerprint(self.archive),
                    proteins=rec,
                ),
                f,
            )

        # Compact the member into a shard zip, write the portable catalog, and generate a pinned manifest
        folder = self.root / 'scores/RaSP'
        folder.mkdir(parents=True)
        self.shard = folder / 'scores_00000.zip'
        with zipfile.ZipFile(self.archive) as z:
            obj = compact_member(z, self.meta)
        with zipfile.ZipFile(self.shard, 'w') as z:
            z.writestr('000.json', json.dumps(obj))

        cat = folder / 'catalog.json.gz'
        with gzip.open(cat, 'wt') as f:
            json.dump(
                dict(
                    schema='mvapred-rasp-portable-v1',
                    proteins=rec,
                    locations={
                        'x.csv': {
                            'shard': 'scores/RaSP/scores_00000.zip',
                            'key': '000.json',
                        }
                    },
                ),
                f,
            )

        self.manifest = self.root / 'manifest.json'
        self.manifest.write_text(
            json.dumps(
                dict(
                    schema='mvapred-portable-extension-v1',
                    files={
                        p.relative_to(self.root).as_posix(): dict(
                            bytes=p.stat().st_size, sha256=sha(p)
                        )
                        for p in (cat, self.shard)
                    },
                )
            )
        )
        self.h = sha(self.manifest)

    def tearDown(self):
        # Clean up the temporary directory after each test
        self.t.cleanup()

    def test_exact_replay(self):
        # Verify PortableLookup matches legacy Lookup across hit, miss, and unknown protein/change queries
        with (
            Lookup(self.cat, self.archive, sha(self.cat)) as old,
            PortableLookup(self.root, self.h) as new,
        ):
            for p, ch in [('P', 'A1C'), ('P', 'C2A'), ('P', 'A1D'), ('Q', 'A1C')]:
                self.assertEqual(
                    old.query(p, self.seq, ch), new.query(p, self.seq, ch)
                )
            self.assertEqual(
                new.query('P', self.seq, 'A1C')['sources'][0]['score_ml'],
                '1.00000000000000001',
            )

    def test_archive_not_needed(self):
        # Confirm portable lookups succeed after deleting the original raw archive
        self.archive.unlink()
        with PortableLookup(self.root, self.h) as p:
            self.assertEqual(p.query('P', self.seq, 'C2A')['score'], -0.25)

    def test_corruption(self):
        # Raise RuntimeError when a shard file is corrupted on disk
        with PortableLookup(self.root, self.h) as p:
            self.shard.write_bytes(b'corrupt')
            with self.assertRaises(RuntimeError):
                p.query('P', self.seq, 'A1C')

    def test_bad_sequence(self):
        # Raise RuntimeError when queried with a sequence that does not match the catalog entry
        with PortableLookup(self.root, self.h) as p:
            with self.assertRaises(RuntimeError):
                p.query('P', 'AD', 'A1C')
