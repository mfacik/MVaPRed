"""Pinned public Atlas transport, shared download budget and cache."""
import json
from pathlib import Path

from . import network_v1 as net
from .clinical_remote import ClinicalRemote
from .region_annotations import RegionAtlas

# Pinned dataset info and manifest hash for the Region Atlas
REPO = 'mfacik/MVaPRED_datasets'
REVISION = '35a9936456e2b6bb3a4cda69b4f3ffaf7f1336e2'
PREFIX = 'region_atlas/20261217'
MANIFEST = {'bytes': 13223,
            'sha256': '4a4304355d6b5c2b5bfb0c2887ea3e25e6b4943d11d5e6ad326206116b2d1358'}


class RegionRemote(ClinicalRemote):
    """Reuse the existing size-bounded, checksum-checked download transport."""
    def __init__(self, cache, offline, token, budget):
        # Set up cache path, download URL, and load the pinned manifest
        self.root = net.safe(Path(cache) / 'region_atlas' / REVISION)
        self.offline, self.token, self.budget = offline, token, budget
        self.base = f'https://huggingface.co/datasets/{REPO}/resolve/{REVISION}/{PREFIX}/'
        self.manifest = json.loads(self.file('manifest.json', MANIFEST).read_text(encoding='utf-8'))


class RemoteRegionAtlas(RegionAtlas):
    def __init__(self, cache, offline, token, budget):
        # Wrap the remote transport and initialize the atlas reader
        self.transport = RegionRemote(cache, offline, token, budget)
        super().__init__(self.transport.root, MANIFEST['sha256'])

    def file(self, name):
        # RegionAtlas provides names from the pinned manifest only.
        return self.transport.file(name, self.manifest['files'][name])


def local_atlas(path):
    # Open a local atlas folder with the pinned manifest checksum
    return RegionAtlas(path, MANIFEST['sha256'])
