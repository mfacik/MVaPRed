"""Download only pinned clinical panel shards, with a bounded reusable cache."""
import hashlib
import json
import os
from pathlib import Path
import tempfile
from urllib.parse import quote

from . import network_v1 as net

# Pinned dataset info and expected manifest hash
REPO = 'mfacik/MVaPRED_datasets'
REVISION = 'c896de7a3246db53e9a520ca69a585ab0f4aadcc'
PREFIX = 'clinical_research/20261217'
MANIFEST = {'bytes': 5489, 'sha256': '2b2438807a65bcb11dfcdee3daaaf7da67c15b84d5d0d61cc81ed3b7657c24b7'}


class ClinicalRemote:
    def __init__(self, cache, offline, token, budget):
        # Set up the cache folder and base download URL, then load the manifest
        self.root = net.safe(Path(cache) / 'clinical' / REVISION)
        self.offline = offline
        self.token = token
        self.budget = budget
        self.base = f'https://huggingface.co/datasets/{REPO}/resolve/{REVISION}/{PREFIX}/'
        self.manifest = json.loads(self.file('manifest.json', MANIFEST).read_text(encoding='utf-8'))

    def file(self, name, entry):
        # The requested path and digest are pinned by the trusted local source
        # manifest. A corrupt or unavailable source is never a missing score.
        net.req(name == 'manifest.json' or self.manifest['files'].get(name) ==
                {k:entry[k] for k in ('bytes','sha256')}, 'Clinical remote manifest mismatch')
        path = net.safe(self.root / name)
        size, sha = entry['bytes'], entry['sha256']

        # Reuse the cached file if its size and hash still match
        if path.is_file():
            net.req(path.stat().st_size == size and net.sha(path) == sha,
                    'Clinical cache checksum mismatch: ' + name)
            return path

        # Otherwise check offline mode, budget, and disk space before downloading
        net.req(not self.offline, 'Offline clinical cache missing: ' + name)
        self.budget.reserve(size)
        path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=path.parent, prefix='.clinical-', suffix='.part')
        digest = hashlib.sha256()
        total = 0
        linked = False

        # Stream the file to a temp file and check size + hash as it downloads
        try:
            with os.fdopen(fd, 'wb') as out, net.response(self.base + quote(name, safe='/'), self.token) as response:
                for block in iter(lambda: response.read(1024*1024), b''):
                    total += len(block)
                    net.req(total <= size, 'Remote clinical file exceeded pinned size')
                    digest.update(block)
                    out.write(block)
            net.req(total == size and digest.hexdigest() == sha,
                    'Remote clinical file checksum mismatch: ' + name)
            # Link the finished temp file into the cache path
            try:
                os.link(tmp, path)
                linked = True  # path is a hard link to the bytes hashed above
            except FileExistsError:
                pass  # another process installed the file; verify it below
        finally:
            Path(tmp).unlink(missing_ok=True)

           # Verify the final cached file. It is hashed again only if another process installed it.
        net.req(path.stat().st_size == size and (linked or net.sha(path) == sha),
                'Clinical cache checksum mismatch: ' + name)
        import sys
        print('DOWNLOAD VERIFIED', name, total, 'bytes', file=sys.stderr, flush=True)
        return path

    def provenance(self):
        # Return basic metadata and total bytes downloaded in this run
        return dict(clinical_revision=REVISION, clinical_manifest_sha256=MANIFEST['sha256'],
                    downloaded_bytes_this_run=self.budget.used)
