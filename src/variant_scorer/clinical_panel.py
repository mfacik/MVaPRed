"""Read the checksum-pinned clinical score panel without mixing score releases."""
import collections
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

from .clinical_model import ScoreContext
from .score_scale import display_fields
from .model_names import MODEL_NAMES, model_id, model_name, evidence_name
from .adaptive_evidence import AdaptiveEvidence, PROFILE_SHA
from .evidence import load_benchmark_metrics

ASSETS = Path(__file__).resolve().parents[2] / 'models' / 'clinical'
MODES = ('ANY_SCORE', 'ALL12')
SOURCE_SHA = '8f3422ea58df3acf2c3f4d0511685c310a9dce312357b2e97f807addd8eff283'
MODEL_SHA = {
    'ANY_SCORE': '4a2b84ff77c9492d3800d39ccd7403367e9526f916d42e5aa8ffcc0e596aded0',
    'ALL12': 'ee64c7c88832b8480b755b1020c207a238533bd7f6be5ba1c9ff596c3a6e85c4',
}

def require(ok, message):
    if not ok:
        raise ValueError(message)

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def read_pinned(path, expected):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == expected,
            'Clinical metadata checksum mismatch: ' + str(path))
    return json.loads(raw)

def score_value(value):
    # Only recognized missing markers may be imputed. A malformed score is an error.
    if value in ('', 'NA', 'NaN', 'nan', 'None', 'Missing', '.'):
        return None
    n = float(value)
    require(math.isfinite(n), 'Nonfinite clinical score')
    return n

def allele(row):
    return row['chr'], int(row['pos']), row['ref'], row['alt']

def rows(path):
    with gzip.open(path, 'rt', encoding='utf-8', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            require(None not in row and None not in row.values(), 'Malformed clinical row')
            yield row

def string_list(raw):
    value = json.loads(raw or '[]')
    require(isinstance(value, list) and all(isinstance(x, str) for x in value),
            'Invalid annotation list')
    return value

def crossrefs(raw, width):
    value = json.loads(raw or '[]')
    require(isinstance(value, list) and all(
        isinstance(x, list) and len(x) == width and all(isinstance(v, str) for v in x)
        for x in value), 'Invalid cross-reference')
    return value

def benchmark_info():
    # Benchmark metrics describe cohorts, never the confidence of one variant.
    metrics = load_benchmark_metrics(ASSETS / 'benchmark_metrics.json')
    metrics['regional_metrics'] = read_pinned(
        ASSETS / 'regional_metrics.json',
        '12b3ac87ee3d287ab42c0044a7f75990df9481c554aae6d3a0ba24e77c84a38d',
    )
    profile = read_pinned(ASSETS / 'adaptive_evidence_profile.json', PROFILE_SHA)
    metrics['adaptive_evidence'] = profile
    from .regional_benchmarks import extended_metrics, native_metrics
    metrics['expanded_regional_metrics'] = extended_metrics()
    metrics['native_domain_metrics'] = native_metrics()
    # Archived benchmark IDs still identify the exact frozen artifacts.
    metrics['model_names'] = dict(MODEL_NAMES)
    return metrics

class ClinicalPanel:
    """Read only the validated panel, from local or pinned remote cache."""

    def __init__(self, root, mode='ANY_SCORE', remote=None):
        mode = model_id(mode)
        self.root = Path(root).resolve()
        self.mode = mode
        self.model = read_pinned(ASSETS / f'model_{mode}.json', MODEL_SHA[mode])
        self.engine = ScoreContext(self.model, ASSETS / 'adaptive_evidence_profile.json', AdaptiveEvidence)
        self.remote = remote
        source = read_pinned(ASSETS / 'source_manifest.json', SOURCE_SHA)
        self.source_job = source['source_job']
        self.files = {r['path'].split('/candidate/', 1)[1]: r for r in source['files']}
        # The trusted checksums are bundled in source, not supplied by the data folder.
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        require(manifest['source_job'] == self.source_job and manifest['assembly'] == 'GRCh38'
                and manifest['counts'] == source['counts'], 'Incorrect clinical release')
        for name, row in self.files.items():
            require(manifest['files'][name] == {k: row[k] for k in ('bytes', 'sha256')},
                    'Clinical manifest mismatch: ' + name)
        self.verified = {}

    def file(self, name):
        entry = self.files[name]
        # ClinicalRemote.file() already checks size and SHA-256, so the file is not hashed twice.
        remote_checked = False
        if self.remote is not None and name not in self.verified:
            self.remote.file(name, entry)
            remote_checked = True
        path = self.root / name
        require(path.resolve().is_relative_to(self.root) and path.is_file()
                and not any(p.is_symlink() for p in (path, *path.parents)
                            if p != self.root.parent), 'Unsafe or missing clinical file')
        stat = path.stat()
        fingerprint = (stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_ino)
        if name not in self.verified:
            require(stat.st_size == entry['bytes'] and (remote_checked or digest(path) == entry['sha256']),
                    'Clinical file checksum mismatch: ' + name)
            self.verified[name] = fingerprint
        require(fingerprint == self.verified[name], 'Clinical file changed: ' + name)
        return path

    def context(self, row):
        # No ClinVar label, review star, or benchmark membership enters inference.
        native = {f: score_value(row[f]) for f in self.engine.features}
        missing = [f for f, v in native.items() if v is None]
        require(int(row['all12_native_accepted']) == int(not missing), 'Score mask mismatch')
        result = self.engine.score(native)
        model = dict(result, score=result['model_score'], threshold=self.engine.evidence.threshold,
                     mode=self.mode, model_name=model_name(self.mode),
                     available_features=12-len(missing), missing_features=missing,
                     classification=result['binary_prediction'],
                     warning='Research evidence only; not a clinical classification or population risk.')
        model.update(display_fields(model))
        model['evidence_name'] = evidence_name(model.get('evidence'))
        man = crossrefs(row['mane_crossrefs_json'], 3)
        uni = crossrefs(row['uniprot_crossrefs_json'], 4)
        require(man, 'Missing validated MANE cross-reference')
        pos = int(row['protein_pos'])
        require(pos > 0 and row['wt'] in 'ACDEFGHIKLMNPQRSTVWY' and len(row['wt']) == 1
                and row['mut'] in 'ACDEFGHIKLMNPQRSTVWY' and len(row['mut']) == 1
                and row['wt'] != row['mut'], 'Invalid protein substitution')
        # Verified interval categories and provisional source hits are separate.
        # No overlap is not evidence that the protein has no domain or feature.
        regions = string_list(row['region_groups_json'])
        candidates = string_list(row.get('region_candidate_groups_json', '[]'))
        region_sources = json.loads(row.get('region_source_status_json') or '{}')
        require(isinstance(region_sources, dict) and all(
            isinstance(k, str) and isinstance(v, str) for k, v in region_sources.items()),
            'Invalid region source status')
        if regions:
            region_status = 'VERIFIED_NATIVE_OVERLAP'
        elif candidates:
            region_status = 'CANDIDATE_ONLY'
        elif region_sources:
            region_status = 'NO_REPORTED_POSITION_OVERLAP'
        else:
            region_status = 'REGION_METADATA_UNAVAILABLE'
        # Keep all verified cross-references; do not invent one representative isoform.
        ctx = dict(consequence='missense', gene_id=row['gene_version'],
                   ensembl_transcript=row['transcript_version'], ensembl_protein=row['protein_version'],
                   protein_sha256=row['protein_sha256'], protein_position=pos,
                   exon=row['exon_number'], change=f"{row['wt']}{pos}{row['mut']}",
                   mane_crossrefs=man, uniprot_crossrefs=uni,
                   region_groups=regions, region_candidate_groups=candidates,
                   region_source_status=region_sources, region_annotation_status=region_status,
                   model=model, scores={})
        if len(man) == 1:
            ctx.update(refseq_transcript=man[0][0], refseq_protein=man[0][1], role=man[0][2])
        for f, v in native.items():
            ctx['scores'][f] = dict(score=v, status=row.get(f+'_state') or
                                    ('VERIFIED_NATIVE' if v is not None else 'MISSING'))
        ctx['recovery_provenance'] = json.loads(row.get('recovery_provenance_json') or '{}')
        return ctx

    def query_many(self, keys):
        # Stream each required chromosome only once; retain requested alleles only.
        wanted = set(map(tuple, keys))
        contexts = collections.defaultdict(list)
        seen = set()
        coverage = {}
        name = 'clinical_allele_coverage.tsv.gz'
        for row in rows(self.file(name)):
            k = allele(row)
            if k in wanted:
                require(k not in coverage, 'Duplicate coverage allele')
                coverage[k] = row['mane_state']
        self.file(name)
        for chrom in sorted({k[0] for k in wanted if coverage.get(k) == 'HAS_MANE_CONTEXT'}):
            name = f'clinical_scores/chr{chrom}.tsv.gz'
            for row in rows(self.file(name)):
                k = allele(row)
                if k not in wanted:
                    continue
                ident = (k, row['tx_index'], row['transcript_version'], row['protein_version'],
                         row['protein_sha256'], row['protein_pos'], row['wt'], row['mut'])
                require(ident not in seen and coverage.get(k) == 'HAS_MANE_CONTEXT',
                        'Duplicate or inconsistent clinical context')
                seen.add(ident)
                contexts[k].append(self.context(row))
            self.file(name)
        provenance = dict(dataset='verified_clinical_panel', source_job=self.source_job,
                          model_sha256=MODEL_SHA[self.mode], model_mode=self.mode,
                          model_name=model_name(self.mode),
                          verified_files=sorted(self.verified), adaptive_profile_sha256=PROFILE_SHA)
        if self.remote is not None:
            provenance.update(self.remote.provenance())
        results = {}
        for k in wanted:
            found = contexts[k]
            if coverage.get(k) == 'HAS_MANE_CONTEXT':
                require(found, 'Clinical context missing despite coverage record')
                status = 'MISSENSE_CONTEXTS'
            else:
                require(not found, 'Unexpected clinical context')
                status = 'HOLD_NO_EXACT_MANE_CONTEXT' if k in coverage else 'HOLD_OUTSIDE_CLINICAL_PANEL'
            results[k] = dict(query=list(k), status=status, contexts=found, data_access=provenance)
        return results
