"""Compact presentation of residue-level Region Atlas results.

The full matched annotations and benchmark records remain in JSONL.
"""
# Generic chain coverage and additional member signatures are not distinct
# functional findings. Pfam IDs are kept alongside InterPro domains.
HIDDEN = {'CHAIN', 'PDB_CHAIN_RANGE', 'OTHER_NATIVE_FEATURE'}


def title(value):
    # Format snake_case labels as readable sentence-case text
    return value.replace('_', ' ').capitalize()


def compact_regions(ctx):
    """Combine identical source groups while retaining distinct intervals."""
    groups = {}
    position = ctx.get('protein_position')

    for tag in ctx.get('region_tags', []):
        category = tag['category']
        # Skip provisional tags and generic chain/other annotations
        if tag['verification'] != 'VERIFIED_NATIVE' or category in HIDDEN:
            continue
        # Drop member signatures unless they carry a Pfam ID
        if category == 'MEMBER_SIGNATURE' and not tag.get('pfam_id'):
            continue

        start, end = tag['start1'], tag['end1']
        # Double-check the queried residue, including disulfide endpoints.
        if position is not None:
            if tag.get('relationship') == 'BOND_ENDPOINT':
                if position not in (start, end):
                    continue
            elif not start <= position <= end:
                continue

        group = tag.get('native_group') or tag.get('native_name')
        # Non-ID native features can share a generic group (e.g. BINDING).
        # Keep differing names and ligand qualifiers separate.
        formal_id = tag.get('interpro_id') or tag.get('pfam_id')
        ligand_names = tuple(sorted({name for item in tag.get('ligand_annotations', [])
                                     for name in item.get('ligands', [])}))
        key = (category, group) if formal_id else (category, group, tag.get('native_name'), ligand_names)

        # Merge tags sharing the same grouping key and collect their metadata
        entry = groups.setdefault(key, dict(category=category, names=set(), intervals=set(),
                                           ids=set(), sources=set(), named=set(), ligands=set(),
                                           native_group=group))
        if tag.get('name') or tag.get('native_name'):
            name = tag.get('name') or tag['native_name']
            if name not in (tag.get('interpro_id'), tag.get('pfam_id'), tag.get('signature_id'), group):
                entry['names'].add(name)
        entry['intervals'].add((start, end))
        entry['ids'].update(x for x in (tag.get('interpro_id'), tag.get('pfam_id')) if x)
        entry['sources'].update(p['source'] for p in tag.get('provenance', []))
        entry['named'].update(tag.get('named_features', []))
        for ligand in tag.get('ligand_annotations', []):
            entry['ligands'].update(ligand.get('ligands', []))

    # Order categories for consistent display and convert sets to sorted lists
    order = {'DOMAIN': 0, 'MEMBER_SIGNATURE': 1, 'TRANSMEMBRANE': 2, 'REGION': 3,
             'BINDING_SITE': 4, 'ACTIVE_SITE': 5, 'MOTIF': 6, 'FAMILY': 9}
    result = []
    for entry in sorted(groups.values(), key=lambda x: (order.get(x['category'], 7), x['native_group'] or '')):
        for k in ('names', 'intervals', 'ids', 'sources', 'named', 'ligands'):
            entry[k] = sorted(entry[k])
        result.append(entry)
    return result


def region_text(entry):
    # Build a one-line summary for a compacted region entry
    names = ', '.join(entry['names']) or ', '.join(entry['ids']) or title(entry['category'])
    ids = ', '.join(entry['ids'])
    spans = ', '.join(str(a) if a == b else f'{a}-{b}' for a, b in entry['intervals'])
    extra = ', '.join(entry['ligands'])
    if extra:
        names += f' (ligand: {extra})'
    return f"{title(entry['category'])}: {names}" + (f" [{ids}]" if ids and ids != names else '') + f" | aa {spans} | {', '.join(entry['sources'])}"


def compact_metrics(ctx, regions):
    """Use one predefined temporal cohort, not the best-looking cohort."""
    # Collect benchmark keys corresponding to the compacted regions
    keys = set()
    for r in regions:
        keys.add('EXACT:' + r['category'])
        # Native domain statistics are only shown for named InterPro/Pfam IDs.
        if r['ids'] and r['native_group']:
            keys.add('NATIVE:' + r['native_group'])
        keys.update('NAMED:' + n for n in r['named'])

    # Keep one reportable benchmark row per matching region key in the fixed cohort
    selected = {}
    for row in ctx.get('regional_benchmarks', []):
        if (row['cohort'] == 'C_EXPANDED_B_GROUP_DISJOINT' and
                row['region'] in keys and not row['low_support'] and
                all(row.get(k) is not None for k in ('sensitivity', 'specificity', 'mcc', 'auroc'))):
            selected[row['region']] = row
    return [selected[k] for k in sorted(selected)]


def metric_name(row):
    # Format the benchmark region key into a short display name
    prefix, _, name = row['region'].partition(':')
    if prefix == 'NATIVE':
        return (row.get('region_name') or name) + ' [' + name.split(':')[-1] + ']'
    return title(name)


def metrics_text(rows):
    # Join formatted benchmark summaries into a single semicolon-separated string
    return '; '.join(f"{metric_name(r)}: n={r['n']}, Sens={r['sensitivity']:.4f}, Spec={r['specificity']:.4f}, MCC={r['mcc']:.4f}, AUROC={r['auroc']:.4f}" for r in rows)
