import gzip
import hashlib
import io
import json
from pathlib import Path, PureWindowsPath
import tempfile
import unittest
from unittest.mock import patch
from src.variant_scorer import client as client
from src.variant_scorer import network_v1 as network
from src.variant_scorer import mvapred_cli_v1 as local
import test_stage43f_v1 as portable_tests


class ClientTests(unittest.TestCase):
    def setUp(self):
# Create a temporary working folder under the current directory for each test.
        self.t = tempfile.TemporaryDirectory(dir='.')
        self.addCleanup(self.t.cleanup)
# Convert the path to a relative Path object, if possible
        self.root = Path(self.t.name)
        self.root = (
            self.root.relative_to(Path.cwd())
            if self.root.is_absolute()
            else self.root
        )
# Prepare a dummy manifest containing sample file content, a target path, and a SHA256 hash
        self.data = b'abc'
        self.name = 'scores/PROVEAN/chr11/scores.npz'
        self.m = {
            'repository': client.REPO,
            'genome': 'GRCh38',
            'mane': '1.5',
            'files': {
                self.name: {
                    'bytes': 3,
                    'sha256': hashlib.sha256(self.data).hexdigest(),
                }
            },
        }
        self.raw = network.jsonbytes(self.m)
        self.h = hashlib.sha256(self.raw).hexdigest()

    def store(self, offline=False, budget=None, token='hf_mock'):
# Generate a frequently used Store instance in tests with default parameters.
        return client.Store(
            self.root,
            client.REV,
            client.PREFIX,
            self.h,
            token,
            offline,
            budget or client.Budget(),
        )
        
    def test_download_then_offline(self):
# Test download, read-from-cache, and offline mode without ever leaving the network.
        with (
            patch.object(network, 'small', return_value=self.raw) as sm,
            patch.object(network, 'response', return_value=io.BytesIO(self.data)) as get,
        ):
            s = self.store()
            self.assertEqual(s.file(self.name).read_bytes(), self.data)
            self.assertEqual(s.budget.used, len(self.raw) + 3)
# On the second read, the file should come from the cache; the download count should not change
            self.assertEqual(s.file(self.name).read_bytes(), self.data)
            self.assertEqual(get.call_count, 1)
# Verify the revision/prefix information and token parameter of the request URL.
            self.assertIn(client.REV + '/' + client.PREFIX, get.call_args.args[0])
            self.assertEqual(get.call_args.args[1], 'hf_mock')
# In offline mode, the manifest and files should be read from the cache; no network calls should be made
            self.assertEqual(
                self.store(offline=True).file(self.name).read_bytes(),
                self.data,
            )
            self.assertEqual(sm.call_count, 1)
            self.assertEqual(get.call_count, 1)
            
    def test_download_bad_hash(self):
# Verify that the downloaded data has a SHA-256 mismatch and delete the incomplete files.
        with (
            patch.object(network, 'small', return_value=self.raw),
            patch.object(network, 'response', return_value=io.BytesIO(b'bad')),
        ):
            s = self.store()
            with self.assertRaisesRegex(RuntimeError, 'checksum'):
                s.file(self.name)
            self.assertFalse(s.path(self.name).exists())
            self.assertEqual(list(self.root.rglob('*.part')), [])

    def test_bad_manifest(self):
# Check that an error is thrown and the data is not written to disk when a manifest with a corrupted/incorrect hash is received.
        with patch.object(network, 'small', return_value=b'bad'):
            with self.assertRaisesRegex(RuntimeError, 'manifest hash'):
                self.store()
        self.assertFalse((self.root / 'manifest.json').exists())
        
    def test_offline_missing(self):
# Test for appropriate errors and zero network calls for missing manifest and missing cache file in offline mode
        with (
            patch.object(network, 'small') as sm,
            patch.object(network, 'response') as get,
        ):
            with self.assertRaisesRegex(RuntimeError, 'Offline manifest missing'):
                self.store(offline=True)
            (self.root / 'manifest.json').write_bytes(self.raw)
            with self.assertRaisesRegex(RuntimeError, 'Offline cache missing'):
                self.store(offline=True).file(self.name)
            sm.assert_not_called()
            get.assert_not_called()
            
    def test_cache_corruption(self):
# Verify that a checksum error occurs if a cached file becomes corrupted later.
        (self.root / 'manifest.json').write_bytes(self.raw)
        s = self.store(offline=True)
        p = s.path(self.name)
        p.parent.mkdir(parents=True)
        p.write_bytes(b'bad')
        with self.assertRaisesRegex(RuntimeError, 'Cached file checksum'):
            s.file(self.name)

    def test_budget_and_path(self):
# Test for download budget overruns and path traversal/absolute/backslash invalid paths
        with (
            patch.object(network, 'small', return_value=self.raw),
            patch.object(network, 'response') as get,
        ):
            s = self.store(budget=client.Budget(len(self.raw) + 2))
            with self.assertRaisesRegex(RuntimeError, 'Download cap'):
                s.file(self.name)
            get.assert_not_called()
            for name in ('../x', '/tmp/x', 'scores\\x'):
                with self.assertRaises(RuntimeError):
                    s.path(name)
    def test_routes(self):
# Testing the redirection of legacy/local routes to approved remote routes and mappings.
        from unittest.mock import MagicMock
        e = client.Client.__new__(client.Client)
        e.roots = {'provean': Path('old/provean')}
        e.base = MagicMock()
        e.ext = MagicMock()
        e.mapping = {
            'old/base/chr11/scores.npz': 'scores/GPN_Star/chr11/scores.npz'
        }
        e.verified('old/provean/chr11/scores.npz')
        e.ext.file.assert_called_once_with(self.name)
        e.verified('old/base/chr11/scores.npz')
        e.base.file.assert_called_once_with(
            e.mapping['old/base/chr11/scores.npz']
        )
        with self.assertRaisesRegex(RuntimeError, 'No approved remote'):
            e.verified('unknown')
            
    def test_windows_manifest_routes(self):
# Verify that Windows-style backslash (\) paths also resolve to correct routes.
        from unittest.mock import MagicMock
        e = client.Client.__new__(client.Client)
        e.roots = {'provean': PureWindowsPath('old/provean')}
        e.base = MagicMock()
        e.ext = MagicMock()
        e.mapping = {
            'old/base/chr11/scores.npz': 'scores/GPN_Star/chr11/scores.npz'
        }
        with patch.object(client, 'Path', PureWindowsPath):
            e.verified(r'old\provean\chr11\scores.npz')
            e.ext.file.assert_called_once_with(self.name)
            e.verified(r'old\base\chr11\scores.npz')
            e.base.file.assert_called_once_with(
                e.mapping['old/base/chr11/scores.npz']
            )

    def test_all_local_pins(self):
# Verify the fixed SHA-256 values ​​of configuration, dependencies, index, network, and model files.
        q = json.loads(
            local.pin(local.CFG, client.CFG_SHA).read_text(encoding='utf-8')
        )
        for name, h in q['dependencies'].items():
            local.pin(name, h)
        local.pin(q['index_config']['path'], q['index_config']['sha256'])
        local.pin(network.CFG, client.NET_SHA)
        local.pin('models/model.json', client.MODEL_SHA)

    def test_pinned_model(self):
# Test the feature list of the fixed model and its scoring behavior with median/blank inputs.
        m = json.loads(
            local.pin('models/model.json', client.MODEL_SHA).read_text()
        )
        self.assertEqual(tuple(m['features']), local.FEATURES)
        from src.variant_scorer.ridge_model_v1 import score_one
        result = score_one(m, dict(zip(m['features'], m['median'])))
        self.assertEqual(result['available_features'], 12)
        self.assertTrue(0 < result['score'] < 1)
        self.assertIsNone(score_one(m, {})['score'])

    def test_rasp_lazy_native_replay(self):
# Using previous fixture data, first lazy-check the catalog and then the score shard as needed.
        fixture = portable_tests.PortableTests('test_exact_replay')
        fixture.setUp()
        self.addCleanup(fixture.tearDown)
        cat = fixture.root / 'scores/RaSP/catalog.json.gz'
        shard = fixture.shard
        data = {
            cat.relative_to(fixture.root).as_posix(): cat.read_bytes(),
            shard.relative_to(fixture.root).as_posix(): shard.read_bytes(),
        }
# Update the manifest with the extension scheme and file hashes.
        self.m.update(
            schema='mvapred-portable-extension-v1',
            files={
                k: {'bytes': len(v), 'sha256': hashlib.sha256(v).hexdigest()}
                for k, v in data.items()
            },
        )
        self.raw = network.jsonbytes(self.m)
        self.h = hashlib.sha256(self.raw).hexdigest()
        calls = []

        def fetch(url, token):
# Save the requested relative file key and return the corresponding dummy data
            k = url.split(client.PREFIX, 1)[1]
            calls.append(k)
            return io.BytesIO(data[k])
        with (
            patch.object(network, 'small', return_value=self.raw),
            patch.object(network, 'response', side_effect=fetch),
        ):
            s = self.store()
            with client.RemoteRaSP(s) as lookup:
# Only the catalog should be downloaded; a non-matching query should not pull any shards
                self.assertEqual(calls, ['scores/RaSP/catalog.json.gz'])
                self.assertEqual(
                    lookup.query('Q', 'AC', 'A1C')['status'],
                    'MISSING_NO_MAPPED_SOURCE',
                )
                self.assertEqual(len(calls), 1)
# Verify the expected score and resource value in the first matching variant.
                got = lookup.query('P', 'AC', 'A1C')
                self.assertEqual(got['score'], 1.0)
                self.assertEqual(
                    got['sources'][0]['score_ml'],
                    '1.00000000000000001',
                )

# In the second variant query, check that the relevant shard zip has also been downloaded.
                self.assertEqual(lookup.query('P', 'AC', 'C2A')['score'], -0.25)
                self.assertEqual(
                    calls,
                    [
                        'scores/RaSP/catalog.json.gz',
                        'scores/RaSP/scores_00000.zip',
                    ],
                )

if __name__ == '__main__':
    unittest.main()
