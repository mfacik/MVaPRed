"""Attach supplementary annotations without changing model inputs or scores."""
import re

from .region_remote import REVISION, MANIFEST, RemoteRegionAtlas, local_atlas
from .region_annotations import require
from .regional_benchmarks import region_keys, metrics_for, METRICS_SHA, NATIVE_SHA

# Standard 20 amino acid one-letter codes
AA = 'ACDEFGHIKLMNPQRSTVWY'


def attach_regions(records, cache, offline, token, budget, mode=None,
                   local_path=None, disabled=False):
    # Collect only missense contexts; non-missense records do not get region annotations
    contexts = [c for r in records for c in r.get('contexts', [])
                if c.get('consequence') == 'missense']
    if not contexts:
        return records
    if disabled:
        # Mark contexts as skipped when the user disables region lookup
        for c in contexts:
            c['region_detail_status'] = 'DISABLED_BY_USER'
        return records

    # Validate each substitution and build exact-protein lookup queries
    queries = []
    for c in contexts:
        match = re.fullmatch(f'([{AA}])([1-9][0-9]*)([{AA}])', c.get('change', ''))
        require(match is not None, 'Region lookup requires a validated protein substitution')
        wt, pos, alt = match.groups()
        pos = int(pos)
        require(wt != alt and int(c.get('protein_position', pos)) == pos,
                'Inconsistent protein position')
        require(c.get('ensembl_protein') and c.get('protein_sha256'),
                'Missing exact protein identity for region lookup')
        c['protein_position'] = pos
        queries.append(dict(protein_version=c['ensembl_protein'],
                            protein_sha256=c['protein_sha256'],
                            protein_position=pos, wt=wt))

    # Open either a local atlas release or the pinned remote cache client
    atlas = local_atlas(local_path) if local_path else RemoteRegionAtlas(cache, offline, token, budget)
    # Region membership is independent of the selected predictor.
    found = atlas.annotate_many(queries)
    # No ligand qualifier supplement ships with this release (see region_keys).
    supplements = None
    require(len(found) == len(contexts), 'Region context count mismatch')

    for c, result in zip(contexts, found):
        # Preserve the clinical panel's previous, coarse annotations for comparison.
        old = {k: c[k] for k in ('region_groups', 'region_candidate_groups',
                                  'region_source_status', 'region_annotation_status') if k in c}
        if old:
            # Flag whether the new atlas output matches the prior panel summary
            comparison = ('MATCH' if sorted(old.get('region_groups', [])) == result['verified_categories']
                          and sorted(old.get('region_candidate_groups', [])) == result['candidate_categories']
                          and old.get('region_source_status', {}) == result['source_status']
                          else 'DIFFERENT_OR_ADDITIONAL_ATLAS_METADATA')
            c['region_panel_comparison'] = comparison
            if comparison != 'MATCH':
                c['region_panel_summary'] = old

        # Only a scored, matching clinical model receives cohort benchmark rows.
        # The separate legacy model has no such regional benchmark.
        keys = region_keys(result, supplements)
        model = c.get('model') or {}
        if mode is None or model.get('score') is None or model.get('mode') != mode:
            result['regional_benchmarks'] = []
            result['benchmark_status'] = ('NOT_APPLICABLE_TO_LEGACY_MODEL' 
                                          if mode is None
                                          else 'NO_APPLICABLE_CLINICAL_SCORE')
        else:
            # Check that the model threshold matches the atlas benchmark release before attaching metrics
            expected_threshold = atlas.manifest['benchmark_model']['binary_thresholds'][mode]
            require(model.get('threshold') == expected_threshold, 'Regional benchmark model threshold mismatch')
            result['regional_benchmarks'] = metrics_for(keys, model)
            result['benchmark_status'] = ('AVAILABLE' 
                                          if result['regional_benchmarks']
                                          else 'NO_MATCHING_BENCHMARK')

        # Write the atlas tags, categories, and benchmark fields onto the context
        c.update(region_detail_status=result['annotation_status'],
                 region_annotation_status=result['annotation_status'],
                 region_groups=result['verified_categories'],
                 region_candidate_groups=result['candidate_categories'],
                 region_source_status=result['source_status'],
                 region_tags=result['tags'],
                 region_benchmark_groups=sorted(keys),
                 regional_benchmarks=result['regional_benchmarks'],
                 region_benchmark_status=result['benchmark_status'])

    # Attach atlas revisions, hashes, and byte counts to records with missense contexts
    for r in records:
        if any(c.get('consequence') == 'missense' for c in r.get('contexts', [])):
            # Copy provenance; panel queries may share a single dictionary.
            info = dict(r.get('data_access', {}))
            info.update(region_atlas_revision=REVISION, region_atlas_manifest_sha256=MANIFEST['sha256'],
                        region_atlas_run=atlas.manifest['atlas_run'],
                        regional_metrics_sha256=METRICS_SHA, native_domain_metrics_sha256=NATIVE_SHA,
                        ligand_supplement_sha256=None,
                        region_access='local_release' if local_path else 'pinned_remote_cache',
                        downloaded_bytes_this_run=budget.used)
            r['data_access'] = info
    return records
