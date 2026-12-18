"""Standalone, exact-protein, multi-label Region Atlas lookup (standard library)."""
import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path

# Hash-bucket layout and allowed annotation constants
BUCKETS = [f"{i:02x}" for i in range(32)]
VERIFIED = {'NATIVE_REGION_EXACT_SEQUENCE', 'NATIVE_BOND_ENDPOINTS'}
CANDIDATES = {'NATIVE_INTERVAL_CANDIDATE', 'CHAIN_RANGE_ONLY'}
SOURCES = ('UniProt', 'InterPro', 'mobidb', 'disprot', 'SIFTS')
BRIDGE_FIELDS = ('protein_version', 'protein_sha256', 'native_accessions_json', 'sequence')
INTERVAL_FIELDS = ('source', 'native_accession', 'sequence_sha256', 'start1', 'end1',
                   'native_group', 'group_name', 'category', 'evidence_tier', 'native_locator', 'scope')
FUNCTIONAL = {'ACTIVE_SITE', 'BINDING_SITE', 'FUNCTIONAL_SITE', 'DNA_BINDING',
              'NUCLEOTIDE_BINDING', 'CALCIUM_BINDING', 'CONSERVED_SITE', 'ZINC_FINGER',
              'MOTIF', 'MODIFIED_RESIDUE', 'POST_TRANSLATIONAL_MODIFICATION',
              'GLYCOSYLATION', 'DISULFIDE', 'CROSS_LINK', 'LIPIDATION'}


def require(ok, msg):
    # Raise ValueError when a validation or integrity check fails
    if not ok:
        raise ValueError(msg)


def sha(path):
    # Stream a file in 1 MiB chunks to compute its SHA-256 hex digest
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def bucket(h):
    # Map a 64-char hex protein SHA-256 to one of the 32 bucket names
    require(isinstance(h, str) and re.fullmatch('[0-9a-f]{64}', h), 'Invalid protein SHA256')
    return f"{int(h[:2], 16) % len(BUCKETS):02x}"


def rows(path, fields):
    # Read a gzipped TSV and verify exact column names and complete rows
    with gzip.open(path, 'rt', encoding='utf8', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        require(reader.fieldnames == list(fields), 'Invalid schema: ' + str(path))
        for row in reader:
            require(None not in row and None not in row.values(), 'Malformed annotation row')
            yield row


def overlap(pos, start, end, scope):
    # Check bond endpoints only at boundaries; otherwise check inclusive interval overlap
    return pos in (start, end) if scope == 'NATIVE_BOND_ENDPOINTS' else start <= pos <= end


def candidate_key(r):
    # Build a compact summary key for candidate interval categories
    return ':'.join((r['source'], r['evidence_tier'], r['category']))


def ids(group):
    # Extract InterPro and Pfam identifiers from a native group string if present
    ipr = re.fullmatch(r'InterPro:(IPR\d+)', group)
    pfam = re.fullmatch(r'Signature:PFAM:(PF\d+(?:\.\d+)?)', group, re.I)
    return (ipr.group(1) if ipr else None, pfam.group(1) if pfam else None)


def provenance(r, sources):
    # Package source, accession, coordinates, and release info for one hit
    return dict(source=r['source'], native_accession=r['native_accession'],
                sequence_sha256=r['sequence_sha256'], native_locator=r['native_locator'],
                source_release=sources.get(r['source']), evidence_tier=r['evidence_tier'],
                scope=r['scope'])


def tags(hits, releases):
    """Collapse exact same biological assertion, retaining all supporting source rows."""
    by_tag = {}
    for r in hits:
        start, end = int(r['start1']), int(r['end1'])
        key = (r['source'], r['native_group'], r['group_name'], r['category'], start, end,
               r['scope'], r['evidence_tier'])
        if key not in by_tag:
            # Parse external IDs and check whether group_name just repeats an ID or code
            ipr, pfam = ids(r['native_group'])
            name = r['group_name'].strip()
            # IDs and generic feature labels are not invented full names.
            signature = r['native_group'].split(':',2) if r['native_group'].startswith('Signature:') else None
            missing = (not name or name == r['native_group'] or name in (ipr, pfam)
                       or (signature is not None and len(signature)==3 and name==signature[2])
                       or (r['source'] == 'UniProt' and r['native_group'] == 'UniProt:' + name))
            relationship = ('BOND_ENDPOINT' if r['scope'] == 'NATIVE_BOND_ENDPOINTS'
                            else 'RESIDUE_OVERLAP' if start == end else 'INTERVAL_OVERLAP')
            by_tag[key] = dict(category=r['category'], name=None if missing else name,
                               native_name=name, name_status='NOT_PROVIDED' if missing else 'SOURCE_LABEL',
                               native_group=r['native_group'], interpro_id=ipr, pfam_id=pfam,
                               signature_database=signature[1] if signature and len(signature)==3 else None,
                               signature_id=signature[2] if signature and len(signature)==3 else None,
                               start1=start, end1=end, relationship=relationship,
                               annotation_type='FUNCTIONAL_FEATURE' if r['category'] in FUNCTIONAL else 'REGION_FEATURE',
                               verification='VERIFIED_NATIVE' if r['scope'] in VERIFIED else 'PROVISIONAL',
                               provenance=[])
        # Deduplicate provenance entries per tag
        p = provenance(r, releases)
        if p not in by_tag[key]['provenance']:
            by_tag[key]['provenance'].append(p)
    result = [by_tag[k] for k in sorted(by_tag)]
    # Strict spatial containment is not a database parent-child or functional assertion.
    for i, t in enumerate(result):
        t['tag_id'] = f'T{i+1}'
    # Record which other tags strictly enclose each tag within the same verification tier
    for t in result:
        t['spatially_contained_in'] = [p['tag_id'] for p in result if
            p['verification'] == t['verification'] and
            p['relationship'] != 'BOND_ENDPOINT' and t['relationship'] != 'BOND_ENDPOINT' and
            p['start1'] <= t['start1'] <= t['end1'] <= p['end1'] and
            (p['start1'], p['end1']) != (t['start1'], t['end1'])]
    return result


class RegionAtlas:
    """Locally cached data. The caller supplies the independently trusted manifest hash."""
    def __init__(self, root, manifest_sha256):
        # Verify the manifest, load source releases, and index regional benchmark rows
        self.root = Path(root).resolve()
        manifest = self.root / 'manifest.json'
        require(sha(manifest) == manifest_sha256, 'Region Atlas manifest checksum mismatch')
        self.manifest = json.loads(manifest.read_text(encoding='utf8'))
        require(self.manifest['schema'] == 'mvapred_region_atlas_v1', 'Region Atlas schema')
        self.releases = self.manifest['source_releases']
        self.metrics = json.loads(self.file('regional_metrics.json').read_text(encoding='utf8'))
        self.metrics_by_category = defaultdict(list)
        for r in self.metrics['rows']:
            self.metrics_by_category[r['mode'], r['region']].append(r)

    def file(self, name):
        # Ensure the file stays inside root, exists, and matches manifest size and hash
        p = self.root / name
        entry = self.manifest['files'][name]
        require(p.resolve().is_relative_to(self.root) and p.is_file() and
                p.stat().st_size == entry['bytes'] and sha(p) == entry['sha256'],
                'Region data missing or checksum mismatch: ' + name)
        return p

    def annotate_many(self, contexts, mode=None):
        """contexts: protein_version, protein_sha256, protein_position, wt; scores not used."""
        require(mode in (None, 'ANY_SCORE', 'ALL12'), 'Unrecognized benchmark mode')
        answer = [None] * len(contexts)
        # Group requested contexts by their protein hash bucket
        requests = defaultdict(list)
        for i, c in enumerate(contexts):
            h = c['protein_sha256']
            requests[bucket(h)].append((i, c))
        for b, batch in requests.items():
            # Load protein sequence and native accession mappings for requested proteins
            wanted = {(c['protein_version'], c['protein_sha256']) for _, c in batch}
            mappings = {}
            for r in rows(self.file(f'proteins/{b}.tsv.gz'), BRIDGE_FIELDS):
                k = r['protein_version'], r['protein_sha256']
                if k in wanted:
                    require(k not in mappings, 'Duplicate protein identity')
                    require(hashlib.sha256(r['sequence'].encode('ascii')).hexdigest() == k[1],
                            'Protein sequence hash mismatch')
                    mappings[k] = r['sequence'], json.loads(r['native_accessions_json'])
            # The published files are hash buckets. Read each required bucket
            # once and retain only intervals hitting requested residues.
            positions = defaultdict(set)
            for _, c in batch:
                k = c['protein_version'], c['protein_sha256']
                if k not in mappings:
                    continue
                seq, accessions = mappings[k]
                pos = int(c['protein_position'])
                require(1 <= pos <= len(seq) and seq[pos-1] == c['wt'], 'Protein reference residue mismatch')
                for accession in accessions:
                    positions[accession, k[1]].add(pos)
            # Collect overlapping intervals and track which sources had any intervals
            intervals = defaultdict(list)
            available_sources = defaultdict(set)
            for r in rows(self.file(f'intervals/{b}.tsv.gz'), INTERVAL_FIELDS):
                key = r['native_accession'], r['sequence_sha256']
                if key not in positions:
                    continue
                available_sources[key].add(r['source'])
                start, end = int(r['start1']), int(r['end1'])
                for pos in positions[key]:
                    if overlap(pos, start, end, r['scope']):
                        intervals[key, pos].append(r)
            # Build the final annotation record for each context in the bucket
            for i, c in batch:
                k = c['protein_version'], c['protein_sha256']
                base = dict(annotation_status='NO_EXACT_PROTEIN_BRIDGE', tags=[], verified_categories=[],
                            candidate_categories=[], source_status={}, regional_benchmarks=[],
                            benchmark_status='NOT_APPLICABLE', atlas_run=self.manifest['atlas_run'])
                if k not in mappings:
                    answer[i] = base
                    continue
                seq, accessions = mappings[k]
                pos = int(c['protein_position'])
                require(1 <= pos <= len(seq) and seq[pos-1] == c['wt'], 'Protein reference residue mismatch')
                available, hit_sources, hit = set(), set(), []
                for a in accessions:
                    available.update(available_sources[a, k[1]])
                    for r in intervals[(a, k[1]), pos]:
                        hit.append(r)
                        hit_sources.add(r['source'])
                verified = sorted({r['category'] for r in hit if r['scope'] in VERIFIED})
                candidate = sorted({candidate_key(r) for r in hit if r['scope'] in CANDIDATES})
                base.update(tags=tags(hit, self.releases), verified_categories=verified,
                            candidate_categories=candidate,
                            annotation_status='VERIFIED_NATIVE_OVERLAP' if verified else
                            'CANDIDATE_ONLY' if candidate else 'NO_REPORTED_POSITION_OVERLAP' if available
                            else 'NO_MATCHED_NATIVE_INTERVALS',
                            source_status={s:'POSITION_OVERLAP' if s in hit_sources else
                                'MATCHED_INTERVALS_NO_POSITION_OVERLAP' if s in available else
                                'NO_MATCHED_NATIVE_INTERVALS' for s in SOURCES})
                # Attach cohort-level regional benchmarks when a benchmark mode is requested
                if mode:
                    base['regional_benchmarks'] = [dict(r, predictor='MVaPRed',
                        experiment=self.manifest['benchmark_model']['experiment'],
                        primary_job=self.metrics['primary_job'], granularity='REGION_CATEGORY',
                        scope='Cohort-level performance; overlapping strata; not individual confidence',
                        low_support=min(r['positive'], r['negative']) < 20)
                        for cat in verified for r in self.metrics_by_category[mode, cat]]
                    base['benchmark_status'] = 'AVAILABLE' if base['regional_benchmarks'] else 'NO_MATCHING_BENCHMARK'
                answer[i] = base
        return answer
