"""Match verified tags to the frozen regional evaluation, not clinical risk."""
import csv
import gzip
import hashlib
import io
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from .region_taxonomy import FAMILY, DOMAIN, named
from .model_names import model_name

# Folder with frozen regional benchmark assets and their expected SHA-256 hashes
ASSETS = Path(__file__).resolve().parents[2] / 'models' / 'clinical'
METRICS_SHA = '9c3a057f529d0d519a5fb7d60425eebf19bd010cd1e19d11befa66c5056f9316'
NATIVE_SHA = '3781800f90a1d821906e85dad5c62060ab6feea46bc76d56e4cbf3c9531bcee6'
LIGAND_SHA = '0d5c81c5f7a3ed8215ae66071387a7af8e4750a9090845532731277568d51f51'


def checked(name, expected):
    # Read an asset file and make sure its SHA-256 matches the pinned hash
    raw = (ASSETS / name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError('Regional benchmark checksum mismatch: ' + name)
    return raw


@lru_cache(maxsize=1)
def extended_metrics():
    # Load the expanded regional benchmark table and verify the model hash
    data = json.loads(checked('regional_metrics_expanded.json', METRICS_SHA))
    # Check that these results refer to the exact models used by the client.
    from .clinical_panel import MODEL_SHA
    if data['schema'] != 'mvapred_regional_benchmark_v2' or data['model_sha256'] != MODEL_SHA:
        raise ValueError('Regional benchmark model mismatch')
    return data


@lru_cache(maxsize=1)
def ligand_index():
    # The supplement contains native FT qualifiers for clinical benchmark sites.
    # A missing supplement or unmatched locator is not a negative binding result.
    if not (ASSETS / 'ligand_provenance.tsv.gz').exists():
        return None
    raw = gzip.decompress(checked('ligand_provenance.tsv.gz', LIGAND_SHA))

    # Index deduplicated ligand qualifiers by locator, accession, sequence hash, and span
    index = defaultdict(list)
    for row in csv.DictReader(io.StringIO(raw.decode('utf-8')), delimiter='\t'):
        key = (row['native_locator'], row['accession'], row['sequence_sha256'],
               int(row['start1']), int(row['end1']))
        item = dict(tag=row['tag'], ligands=json.loads(row['ligands_json']),
                    ligand_ids=json.loads(row['ligand_ids_json']))
        if item not in index[key]:
            index[key].append(item)
    return index


def region_keys(result, supplements=None):
    """Return each distinct benchmark group once, with no provisional matches."""
    keys = set()
    # Add exact category keys and broader family keys for verified regions
    categories = set(result['verified_categories'])
    keys.update('EXACT:' + cat for cat in categories)
    keys.update('FAMILY:' + family for family, members in FAMILY.items()
                if categories & members)

    # Enrich each verified tag with native IDs, derived names, and ligand qualifiers
    for tag in result['tags']:
        if tag['verification'] != 'VERIFIED_NATIVE':
            continue
        if tag['category'] in DOMAIN:
            keys.add('NATIVE:' + tag['native_group'])
        # Apply exactly the same name rules as the benchmark, not keyword
        # guesses from the gene or protein family of a binding-site residue.
        derived = named({'category': tag['category'], 'group_name': tag['native_name']})
        matches = []
        if tag['category'] == 'BINDING_SITE':
            for source in tag['provenance']:
                if source['source'] != 'UniProt' or supplements is None:
                    continue
                key = (source['native_locator'], source['native_accession'],
                       source['sequence_sha256'], tag['start1'], tag['end1'])
                for row in supplements.get(key, []):
                    matches.append(dict(row, native_locator=key[0],
                                        native_accession=key[1], sequence_sha256=key[2]))
                    derived.add(row['tag'])
            tag['ligand_status'] = ('VERIFIED_NATIVE_QUALIFIER' if matches else
                                    'QUALIFIER_NOT_IN_SUPPLEMENT' if supplements is not None else
                                    'QUALIFIER_SUPPLEMENT_NOT_AVAILABLE')
            tag['ligand_annotations'] = matches
        tag['named_features'] = sorted(derived)
        keys.update('NAMED:' + feature for feature in derived)
    return keys


@lru_cache(maxsize=1)
def native_metrics():
    """Read the compact, reportable native ID results with numeric values."""
    # Parse numeric counts and optional metrics from the TSV table
    text = checked('native_domain_metrics.tsv', NATIVE_SHA).decode('utf-8')
    records = []
    for row in csv.DictReader(io.StringIO(text), delimiter='\t'):
        for field in ('n', 'positive', 'negative'):
            row[field] = int(row[field])
        for field in ('sensitivity', 'specificity', 'mcc', 'auroc', 'auprc'):
            row[field] = float(row[field]) if row[field] else None
        row['support'] = 'REPORTABLE'
        records.append(row)
    return records


@lru_cache(maxsize=1)
def benchmark_index():
    # Combine expanded and native benchmark rows into one (mode, region) lookup table
    data = extended_metrics()
    by_key = defaultdict(list)
    for row in data['rows']:
        by_key[row['mode'], row['region']].append(row)
    # Only reportable native-domain rows were exported. Do not invent values
    # for a native ID omitted from this table because of insufficient support.
    for row in native_metrics():
        by_key[row['mode'], row['region']].append(row)
    return by_key


def metrics_for(keys, model):
    """Use the partial-score stratum when the ANY_SCORE model has missing inputs."""
    mode = model['mode']
    # Switch to the partial-score benchmark subset if ANY_SCORE has fewer than 12 features
    subset = 'ANY_PARTIAL' if mode == 'ANY_SCORE' and model['available_features'] < 12 else mode
    index = benchmark_index()
    rows = []
    for key in sorted(keys):
        for raw in index.get((subset, key), []):
            entry = dict(raw)
            entry.update(predictor='MVaPRed', model_mode=mode, model_name=model_name(mode),
                         benchmark_subset_name=model_name(subset), primary_job=extended_metrics()['primary_job'],
                         granularity=key.split(':', 1)[0], low_support=raw['support'] != 'REPORTABLE',
                         scope='Cohort-level performance; overlapping strata; not individual confidence')
            if 'threshold' in entry and entry['threshold'] != model['threshold']:
                raise ValueError('Regional benchmark threshold mismatch')
            # Small strata remain visible by denominator, not as reliable performance.
            if entry['low_support']:
                keep = ('mode','cohort','region','n','positive','negative','groups','support',
                        'predictor','model_mode','model_name','benchmark_subset_name','primary_job','granularity','low_support','scope')
                entry = {k: entry[k] for k in keep if k in entry}
            rows.append(entry)
    return rows
