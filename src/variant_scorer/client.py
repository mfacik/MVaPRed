"""Standalone MVaPRed client; pinned, read-only HF data, no training."""
import argparse
import collections
import copy
import functools
import getpass
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import socket
import sys
import tempfile
from urllib.parse import quote
from . import mvapred_cli_v1 as local, network_v1 as net
from .rasp_portable_v1 import PortableLookup
from .hpc import resource_guard
from .reporting import write_reports
from .score_scale import display_fields
from .model_names import CLI_MODES, cli_mode, model_name

# Pinned Hugging Face dataset commits and SHA-256 checksums
REPO = 'mfacik/MVaPRED_datasets'
BASE = 'be1c3c8be45e92708363769fb78b046abf0dfca9'
REV = '686adb20e29ead97a6e34167cebcff88b0d30bbd'
PREFIX = 'extensions/v0.1.2-dev/'
EXT_SHA = 'ed4c4cf932a9f0ac8114fdaa1828397e5e589c01c6d6ffa3d306772229c940e7'
MODEL_SHA = '94bbac0976beabeb95adee75c8cda314ec91ba9c0a382a7a8bdd76a5d3fb979e'
CFG_SHA = '4479e74fc1c2c395a723fb73bb93be5376ccb351f8b55e0a477d113cdd5abf71'
NET_SHA = '7513134e62b93024fd8b1e93de488ba275bfae5e63f030da94d681a76ab39d18'
CACHE = Path('.mvapred_cache')
req = net.req

class Budget:
    def __init__(self, limit=1024**3):
        # Track how many bytes we can still download in this run
        self.limit = limit
        self.used = 0
    def reserve(self, n):
        # Stop if this download would go over the cap
        req(0 <= n <= self.limit - self.used, 'Download cap reached; rerun to reuse completed cache or split input')
        self.used += n

class Store:
    """One immutable remote manifest and its local cache. Fail closed on integrity/network error."""
    def __init__(self, root, revision, prefix, manifest_sha, token, offline, budget):
        # Set up cache paths and remote base URL for this manifest
        self.root = Path(root)
        self.revision = revision
        self.base = 'https://huggingface.co/datasets/' + REPO + '/resolve/' + revision + '/' + prefix
        self.manifest_sha = manifest_sha
        self.token = token
        self.offline = offline
        self.budget = budget
        self.seen = {}
        p = self.path('manifest.json')
        # Download the manifest if it is not cached yet
        if not p.is_file():
            req(not offline, 'Offline manifest missing: ' + str(p))
            data = net.small(self.base + 'manifest.json', token, 2*1024**2)
            self.budget.reserve(len(data))
            req(hashlib.sha256(data).hexdigest() == manifest_sha, 'Remote manifest hash mismatch')
            net.write_atomic(p, data)
        # Verify the cached manifest before trusting its file list
        req(net.sha(p) == manifest_sha, 'Cached manifest hash mismatch: ' + str(p))
        self.manifest = json.loads(p.read_text(encoding='utf-8'))
        req(self.manifest['repository'] == REPO and self.manifest['genome'] == 'GRCh38' and self.manifest['mane'] == '1.5', 'Manifest identity mismatch')
    def path(self, name):
        # Reject traversal or weird paths, then resolve safely inside root
        p = PurePosixPath(name)
        req(bool(name) and not p.is_absolute() and '..' not in p.parts and '\\' not in name and p.as_posix() == name, 'Invalid remote path')
        return net.safe(self.root / name)
    def file(self, name):
        # Look up expected size and hash from the pinned manifest
        req(name in self.manifest['files'], 'Unpinned remote file ' + name)
        p = self.path(name)
        x = self.manifest['files'][name]
        size, h = x['bytes'], x['sha256']
        req(type(size) is int and 0 < size <= 1024**3 and re.fullmatch('[0-9a-f]{64}', h), 'Invalid manifest file metadata')
        # Make sure files we already read did not change mid-run
        if name in self.seen:
            req(p.is_file() and local.fingerprint(p) == self.seen[name], 'Cache changed during query ' + name)
            return p
        # Download to a temp file, check hash, and hard-link into place
        downloaded = False        
        if not p.is_file():
            req(not self.offline, 'Offline cache missing: ' + name)
            self.budget.reserve(size)
            p.parent.mkdir(parents=True, exist_ok=True)
            req(shutil.disk_usage(p.parent).free >= size + 32*1024**2, 'Insufficient free disk space')
            fd, tmp = tempfile.mkstemp(dir=p.parent, prefix='.download-', suffix='.part')
            total, digest = 0, hashlib.sha256()
            try:
                with os.fdopen(fd, 'wb') as out, net.response(self.base + quote(name, safe='/'), self.token) as response:
                    for b in iter(lambda: response.read(1024**2), b''):
                        total += len(b)
                        req(total <= size, 'Remote file exceeds expected size')
                        digest.update(b)
                        out.write(b)
                req(total == size and digest.hexdigest() == h, 'Remote file checksum mismatch ' + name)
                try:
                    os.link(tmp, p)
                    downloaded = True  # p is a hard link to the bytes hashed above                    
                except FileExistsError:
                    pass  # another process installed the file; verify below
            finally:
                Path(tmp).unlink(missing_ok=True)
            print('DOWNLOAD VERIFIED', name, total, 'bytes', file=sys.stderr, flush=True)
        # Final check on the cached file before returning its path.
        # A file we just downloaded was hashed while streaming, so it is not hashed again.        
        fp = local.fingerprint(p)
        req(p.stat().st_size == size and (downloaded or net.sha(p) == h) and local.fingerprint(p) == fp, 'Cached file checksum mismatch ' + name)
        self.seen[name] = fp
        return p

class RemoteRaSP(PortableLookup):
    def __init__(self, store):
        # Connect RaSP portable lookups to our verified Store
        self.store = store
        super().__init__(store.root, store.manifest_sha)
    def verified(self, name):
        self.store.file(name)
        # Keep the original pinned native lookup, validation and fingerprint policy.
        return super().verified(name)

class Client(local.Engine):
    """Use the frozen local biological engine; only the file transport changes."""
    def __init__(self, token=None, offline=False, budget=None):
        # Pin configs, model metadata, and both base/extension manifests
        self.budget = budget if budget is not None else Budget()
        q = json.loads(local.pin(local.CFG, CFG_SHA).read_text(encoding='utf-8'))
        iq = json.loads(local.pin(q['index_config']['path'], q['index_config']['sha256']).read_text(encoding='utf-8'))
        nq = json.loads(local.pin(net.CFG, NET_SHA).read_text(encoding='utf-8'))
        for n, h in q['dependencies'].items():
            local.pin(n, h)
        self.model = json.loads(local.pin('models/model.json', MODEL_SHA).read_text(encoding='utf-8'))
        req(q['model']['sha256'] == MODEL_SHA and tuple(self.model['features']) == local.FEATURES and self.model['research_only'] is True and self.model['training_rows'] == 7280, 'Frozen model scope mismatch')
        req(tuple(iq['features']) == local.FEATURES[:-1] and nq['repository'] == REPO and nq['revision'] == BASE, 'Pinned config mismatch')
        self.pins = {**iq['pins'], **{n:x['sha256'] for n,x in iq['files'].items()}}
        self.mapping = {x['source']:n for n,x in nq['files'].items()}
        req(len(self.mapping) == len(nq['files']), 'Duplicate source mapping')
        self.base = Store(CACHE / BASE, BASE, '', nq['manifest_sha256'], token, offline, self.budget)
        self.ext = Store(CACHE / REV, REV, PREFIX, EXT_SHA, token, offline, self.budget)
        req(self.base.manifest['version'] == nq['version'], 'Base manifest version mismatch')
        for name, x in nq['files'].items():
            y = self.base.manifest['files'][name]
            req(x['sha256'] == y['sha256'] == self.pins[x['source']] and x['feature'] == y['feature'], 'Base source pin mismatch ' + name)
        m = self.ext.manifest
        req(m['schema'] == 'mvapred-portable-extension-v1' and m['base_revision'] == BASE and m['model_sha256'] == MODEL_SHA and m['source_catalog_sha256'] == q['catalog']['sha256'] and len(m['files']) == 178, 'Extension scope mismatch')
        self.roots = {k:Path(v['root']) for k,v in iq['jobs'].items()}
        for c in local.b.CHROMS:
            n = (self.roots['provean'] / ('chr'+c) / 'scores.npz').as_posix()
            req(self.pins[n] == m['files']['scores/PROVEAN/chr'+c+'/scores.npz']['sha256'], 'PROVEAN source pin mismatch')
        # Cache recent array loads and load reference/protein indexes
        self.load = functools.lru_cache(maxsize=local.CACHE_SIZE)(self._load)
        self.rasp = RemoteRaSP(self.ext)
        try:
            self.refs = local.d.load_refs({'expected':{'MANE Select':19167,'MANE Plus Clinical':74},'expected_holds':126}, {k:self.verified(n) for k,n in iq['ref'].items()})
            self.intervals = local.Intervals(self.refs)
            self.protein = {}
            for f in local.FEATURES[:4]:
                idx = collections.defaultdict(list)
                for x in local.b.rows(self.verified(self.roots['protein']/f/'index.tsv.gz'), ('sequence_sha256','length','native_key_json','shard','row_offset','finite_non_wt')):
                    req(re.fullmatch(r'scores_\d{5}\.npz',x['shard']), 'Invalid protein shard')
                    idx[x['sequence_sha256']].append(x)
                self.protein[f] = idx
        except BaseException:
            # Close RaSP resources if startup fails halfway through
            self.rasp.close()
            raise
    def verified(self, n):
        # Route PROVEAN files to the extension store and other files to the base store
        p = Path(n)
        if p.parent.parent == self.roots['provean'] and p.name == 'scores.npz':
            return self.ext.file('scores/PROVEAN/'+p.parent.name+'/scores.npz')
        key = p.as_posix()  # Manifest paths are platform-independent POSIX keys.
        req(key in self.mapping, 'No approved remote source for '+key)
        return self.base.file(self.mapping[key])
    def provenance(self):
        # Return a summary of pinned revisions, hashes, and downloaded bytes
        return dict(base_revision=BASE, extension_revision=REV, base_manifest_sha256=self.base.manifest_sha, extension_manifest_sha256=EXT_SHA, model_sha256=MODEL_SHA, base_files=sorted(self.base.seen), extension_files=sorted(self.ext.seen), downloaded_bytes_this_run=self.budget.used)

def rsid_keys(rs, offline):
    # Resolve an rsID to GRCh38 variant keys using cache or network
    req(re.fullmatch(r'rs[1-9]\d{0,19}',rs,re.I), 'Invalid rsID')
    rs = rs.lower()
    p = net.safe(CACHE/'rsids'/(rs+'.json'))
    if not offline:
        x = net.resolve(rs)
        net.write_atomic(p, net.jsonbytes(x))
    else:
        req(p.is_file(), 'Offline rsID cache missing '+rs)
        x = json.loads(p.read_text(encoding='utf-8'))
    req(x['rsid']==rs and x['assembly']=='GRCh38' and re.fullmatch('[0-9a-f]{64}',x['response_sha256']) and 0<len(x['variants'])<=100,'Invalid RefSNP result')
    keys = [local.parse_variant(':'.join(map(str,k))) for k in x['variants']]
    req(len(keys)==len(set(keys)), 'Duplicate RefSNP allele')
    return x, keys

def main(argv=None):
    # Parse CLI arguments for inputs, model backend, caching, and output format
    ap=argparse.ArgumentParser(description='MVaPRed educational GRCh38 missense scoring; Windows/Linux/macOS/WSL')
    ap.add_argument('--assembly', choices=['GRCh38'])
    ap.add_argument('--benchmark-info', action='store_true', help='Print validated clinical-model cohort metrics (no data retrieval)')
    backend = ap.add_mutually_exclusive_group()
    backend.add_argument('--clinical-release', type=Path, help='Use an extracted verified clinical panel instead of downloading its shards')
    backend.add_argument('--legacy', action='store_true', help='Select the Original Reference Model and its pinned data')
    ap.add_argument('--model-mode', type=cli_mode, choices=tuple(CLI_MODES), help='flexible: Flexible-Score Model (default); complete: Complete-Score Model')
    regions = ap.add_mutually_exclusive_group()
    regions.add_argument('--region-atlas', type=Path, help='Use the extracted checksum-verified Region Atlas locally')
    regions.add_argument('--no-regions', action='store_true', help='Skip detailed region retrieval (scores unchanged)')
    ap.add_argument('--offline', action='store_true', help='No network access; use verified cache only')
    ap.add_argument('--prompt-token', action='store_true', help='Enter a private-repository read token without displaying it')
    ap.add_argument('--output-dir', type=Path, default=Path('results'), help='Parent directory for a new run folder (default: results)')
    ap.add_argument('--format', choices=['text','jsonl'], default='text', help='Terminal output format; all three files are always saved')
    g=ap.add_mutually_exclusive_group()
    g.add_argument('--variant', action='append');g.add_argument('--rsid', action='append');g.add_argument('--vcf')
    a=ap.parse_args(argv)
    # Handle standalone benchmark metadata printing and exit early
    if a.benchmark_info:
        if a.variant or a.rsid or a.vcf or a.clinical_release or a.model_mode or a.legacy or a.region_atlas or a.no_regions:
            ap.error('--benchmark-info is a standalone metadata command')
        from .clinical_panel import benchmark_info
        print(json.dumps(benchmark_info(), indent=2, allow_nan=False))
        return
    # Validate required input flags and option combinations
    if not a.assembly or not (a.variant or a.rsid or a.vcf):
        ap.error('--assembly and one variant input are required')
    if a.model_mode and a.legacy:
        ap.error('--model-mode is only for the clinical model')
    # Translate the public option once, before accessing pinned models or metrics.
    selected_mode = CLI_MODES[a.model_mode or 'flexible']
    if a.clinical_release:
        a.clinical_release = a.clinical_release.resolve()
    if a.region_atlas: a.region_atlas = a.region_atlas.resolve()
    if a.vcf: a.vcf=Path(a.vcf).resolve()
    output_dir = a.output_dir.resolve()
    # Do not run this stand-alone internet client on shared ARF nodes. The original
    # staged TRUBA CLI remains the supported prefetch/compute workflow there.
    req(resource_guard.host_kind(socket.gethostname().split('.')[0])=='unknown' and not os.environ.get('SLURM_JOB_ID'), 'Use the original TRUBA prefetch/compute workflow on HPC')
    os.chdir(Path(__file__).resolve().parents[2])
    # Read and optionally validate the Hugging Face token
    token = None if a.offline else os.environ.get('HF_TOKEN')
    if a.prompt_token and not a.offline and not a.clinical_release: token=getpass.getpass('Hugging Face read token: ')
    if token and not a.clinical_release: req(token.startswith('hf_') and not any(c.isspace() for c in token),'Invalid HF token format')
    # Share the per-invocation download cap across scores and annotations.
    budget = Budget()
    from .region_integration import attach_regions
    def annotate(batch, mode):
        return attach_regions(batch, CACHE, a.offline, token, budget, mode,
                              a.region_atlas, a.no_regions)
    def records():
        # Collect and validate input variants from rsIDs, CLI strings, or VCF
        raw=[]
        if a.rsid:
            req(len(a.rsid)<=20,'Limit 20 rsIDs per run')
            for rs in a.rsid:
                x, keys = rsid_keys(rs, a.offline)
                raw.extend((k,x) for k in keys)
        else:
            for s in a.variant or local.vcf_keys(a.vcf):
                try: raw.append((local.parse_variant(s),None))
                except ValueError as ex: yield dict(input=s,status='UNSUPPORTED_INPUT',reason=str(ex))
                req(len(raw)<=1000,'Batch limit 1000 valid alleles; split file')
        req(len(raw)<=1000,'Batch limit 1000 alleles; split file')
        if not raw: return
        # Score with the clinical panel by default
        if not a.legacy:
            # New clinical models must receive the exact recovered panel scores.
            # Never silently substitute scores from the original remote release.
            from .clinical_panel import ClinicalPanel
            if a.clinical_release:
                panel = ClinicalPanel(a.clinical_release, selected_mode)
            else:
                from .clinical_remote import ClinicalRemote
                remote = ClinicalRemote(CACHE, a.offline, token, budget)
                panel = ClinicalPanel(remote.root, selected_mode, remote)
            matches = panel.query_many(k for k, _ in raw)
            batch = []
            for k, rs in raw:
                out = copy.deepcopy(matches[k])
                if rs:
                    out['rsid_resolution'] = {name:v for name,v in rs.items() if name!='variants'}
                batch.append(out)
            yield from annotate(batch, selected_mode)
            return
        # Score with the legacy pinned engine when --legacy is set
        batch = []
        with Client(token, a.offline, budget) as e:
            for k,rs in raw:
                out=e.query(k);out['data_access']=e.provenance()
                out['data_access']['dataset'] = 'original_pinned_release'
                for context in out.get('contexts', []):
                    model = context.get('model')
                    if model:
                        model['classification'] = {'P_LP_LIKE':'LP_P','B_LB_LIKE':'B_LB'}.get(model.get('classification'))
                        model['mode'] = 'LEGACY'
                        model['model_name'] = model_name('LEGACY')
                        model.update(display_fields(model))
                if rs:out['rsid_resolution']={k:v for k,v in rs.items() if k!='variants'}
                batch.append(out)
        yield from annotate(batch, None)
    # Write report files and print the requested terminal summary
    folder, counts = write_reports(records(), local.FEATURES, output_dir)
    if a.format == 'jsonl':
        with (folder/'results.jsonl').open(encoding='utf-8') as f:
            for line in f: print(line, end='', flush=True)
    else:
        print('MVaPRed | RUN COMPLETED')
        print('Queries:', counts['queries'], '| Missense contexts:', counts['missense_contexts'], '| Scored:', counts['scored_contexts'])
        for name in ('summary.txt', 'results.csv', 'results.jsonl'):
            print(name + ':', folder/name)

if __name__=='__main__':
    try:main()
    except (RuntimeError, ValueError, OSError, KeyError) as e:
        print('MVaPRed ERROR:',str(e),file=sys.stderr);raise SystemExit(1)
