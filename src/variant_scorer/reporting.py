"""Human-readable and machine-readable exports. Standard library only."""
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import tempfile

IDENTITY = ('gene', 'gene_id', 'hgnc', 'role', 'refseq_transcript', 'refseq_protein',
            'ensembl_transcript', 'ensembl_protein', 'strand', 'exon', 'cds_offset_0based',
            'wt_codon', 'alt_codon', 'change', 'consequence')
LABELS = {k: 'P/LP (binary group)' for k in ('P_LP_LIKE', 'LP_P')}
LABELS.update({k: 'B/LB (binary group)' for k in ('B_LB_LIKE', 'B_LB')})


def columns(features):
    lead = ('rsid', 'chromosome', 'position_1based', 'ref', 'alt', 'gene', 'change',
            'model_score', 'classification', 'threshold', 'available_features',
            'model_mode', 'evidence', 'evidence_lr', 'evidence_lr_ci95', 'evidence_interval',
            'evidence_support_count', 'evidence_support_groups', 'evidence_extrapolation', 'evidence_interpretation', 'region_annotation_status', 'region_groups',
            'region_candidate_groups', 'region_source_status', 'region_detail_status',
            'region_tags', 'region_benchmark_groups', 'region_benchmark_status', 'regional_benchmarks', 'region_panel_comparison',
            'region_panel_summary', 'region_atlas_revision', 'region_atlas_manifest_sha256',
            'regional_metrics_sha256', 'native_domain_metrics_sha256', 'ligand_supplement_sha256',
            'missing_features', 'query_status', 'consequence',
            'role', 'refseq_transcript', 'refseq_protein')
    return (*lead, *features,
            *(f for f in IDENTITY if f not in lead), 'input', 'reason',
            'base_revision', 'extension_revision', 'model_sha256', 'source_job',
            'protein_position', 'mane_crossrefs', 'uniprot_crossrefs', 'clinical_revision', 'adaptive_profile_sha256')


def flat_rows(record, features):
    key = record.get('query', [None] * 4)
    data = record.get('data_access', {})
    base = dict(zip(('chromosome', 'position_1based', 'ref', 'alt'), key))
    base.update(rsid=record.get('rsid_resolution', {}).get('rsid'),
                input=record.get('input'), query_status=record.get('status'),
                reason=record.get('reason'))
    base.update({k: data.get(k) for k in ('base_revision', 'extension_revision', 'model_sha256', 'source_job', 'clinical_revision', 'adaptive_profile_sha256',
                                                         'region_atlas_revision', 'region_atlas_manifest_sha256',
                                                         'regional_metrics_sha256', 'native_domain_metrics_sha256', 'ligand_supplement_sha256')})
    # Retain HOLD, unsupported and noncoding alleles even with no contexts.
    for ctx in record.get('contexts') or [{}]:
        m = ctx.get('model', {})
        row = dict(base, **{k: ctx.get(k) for k in IDENTITY})
        row.update(model_status=m.get('status'), model_score=m.get('score'),
                   threshold=m.get('threshold'), classification=LABELS.get(m.get('classification'), m.get('classification')),
                   available_features=m.get('available_features'),
                   missing_features=';'.join(m['missing_features']) if 'missing_features' in m else None,
                   warning=m.get('warning'))
        # Clinical evidence is separate from the binary label and from known clinical truth.
        row['model_mode'] = m.get('mode')
        for k in ('evidence', 'evidence_lr', 'evidence_support_count', 'evidence_support_groups', 'evidence_extrapolation', 'evidence_interpretation'):
            row[k] = m.get(k)
        for k in ('evidence_lr_ci95', 'evidence_interval'):
            row[k] = json.dumps(m[k]) if m.get(k) is not None else None
        row['protein_position'] = ctx.get('protein_position')
        row['region_annotation_status'] = ctx.get('region_annotation_status')
        if ctx.get('consequence') == 'missense' and not row['region_annotation_status']:
            row['region_annotation_status'] = 'REGION_METADATA_UNAVAILABLE'
        for k in ('region_detail_status', 'region_benchmark_status', 'region_panel_comparison'):
            row[k] = ctx.get(k)
        for k in ('region_groups', 'region_candidate_groups', 'region_source_status', 'mane_crossrefs', 'uniprot_crossrefs',
                  'region_tags', 'region_benchmark_groups', 'regional_benchmarks', 'region_panel_summary'):
            row[k] = json.dumps(ctx[k], ensure_ascii=False) if k in ctx else None
        scores = ctx.get('scores', {})
        for f in features:
            row[f] = scores.get(f, {}).get('score')
            if row[f] is None and ctx.get('consequence') == 'missense':
                row[f] = 'Missing'
        yield row


def csv_value(value):
    # User-supplied text must not become a spreadsheet formula. Numbers stay numbers.
    if isinstance(value, str) and (value.lstrip().startswith(('=', '+', '-', '@')) or value.startswith(('\t', '\r', '\n'))):
        return "'" + value
    return value


def display(value):
    if value is None:
        return '-'
    if isinstance(value, float):
        return format(value, '.8g')
    # Keep free-form input on one report line.
    return str(value).replace('\r', r'\r').replace('\n', r'\n').replace('\t', r'\t')


def write_text(out, record, rows, features):
    first = rows[0]
    key = ':'.join(str(x) for x in record['query']) if 'query' in record else display(first['input'])
    out.write('\n' + '=' * 78 + '\n')
    out.write(f"Variant: {key} | rsID: {display(first['rsid'])}\n")
    if first['query_status'] != 'MISSENSE_CONTEXTS':
        out.write(f"Status: {display(first['query_status'])}\n")
    if first['reason']:
        out.write(f"Reason: {display(first['reason'])}\n")
    for row in rows:
        if row['consequence'] is None:
            continue
        out.write(f"\n{display(row['gene'] or row['gene_id'])} | {display(row['change'])} | {display(row['role'])}\n")
        out.write(f"Transcript: {display(row['refseq_transcript'])} | Protein: {display(row['refseq_protein'])} | Exon: {display(row['exon'])}\n")
        out.write(f"Codon: {display(row['wt_codon'])} -> {display(row['alt_codon'])} | Consequence: {display(row['consequence'])}\n")
        if row['model_status'] is None:
            continue
        out.write(f"MVaPRed score: {display(row['model_score'])} | Threshold: {display(row['threshold'])}\n")
        out.write(f"Available scores: {display(row['available_features'])}/{len(features)}\n")
        if row['model_mode'] and row['model_mode'] != 'LEGACY':
            evidence = row['evidence'] or 'NOT_EVALUATED'
            out.write(f"Model mode: {display(row['model_mode'])} | Research evidence: {evidence.replace('_', ' ').title()}\n")
            out.write(f"Likelihood ratio: {display(row['evidence_lr'])} | 95% interval: {display(row['evidence_lr_ci95'])} | Support: {display(row['evidence_support_count'])}\n")
        out.write(f"Binary benchmark prediction: {display(row['classification'])} (not a clinical class)\n")
        if row['evidence_interpretation']:
            out.write(f"Research interpretation: {display(row['evidence_interpretation'])}\n")
        if row['model_mode'] == 'LEGACY':
            out.write('Model mode: LEGACY (original pinned model)\n')
        if row['evidence_extrapolation']:
            out.write('Evidence note: pooled interval; score outside the observed B calibration range.\n')
        out.write(f"Region annotation status: {display(row['region_annotation_status'])}\n")
        if row['region_groups'] not in (None, '[]'):
            out.write(f"Verified region categories: {display(row['region_groups'])}\n")
        else:
            out.write('Verified region categories: No verified overlap reported (not biological absence).\n')
        if row['region_candidate_groups'] not in (None, '[]'):
            out.write(f"Provisional region candidates (not confirmed): {display(row['region_candidate_groups'])}\n")
        if row['region_source_status'] not in (None, '{}'):
            out.write(f"Region source status: {display(row['region_source_status'])}\n")
        if row['region_detail_status']:
            out.write(f"Detailed region status: {display(row['region_detail_status'])}\n")
        if row['region_tags']:
            tags = json.loads(row['region_tags'])
            if tags:
                out.write('\nREGIONAL AND FUNCTIONAL ANNOTATIONS\n')
                for tag in tags:
                    name = tag['name'] or tag['native_name'] or tag['native_group']
                    ids = ', '.join(x for x in (tag['interpro_id'], tag['pfam_id'], tag['signature_id']) if x)
                    interval = f"{tag['start1']}-{tag['end1']}" if tag['start1'] != tag['end1'] else str(tag['start1'])
                    out.write(f"  {display(tag['tag_id'])} | {display(tag['category'])}: {display(name)} | aa {interval} | {display(tag['verification'])}\n")
                    if tag['name_status'] == 'NOT_PROVIDED':
                        out.write('    Full name not supplied by source.\n')
                    if ids:
                        out.write(f"    IDs: {display(ids)}\n")
                    out.write(f"    Position relationship: {display(tag['relationship'])}\n")
                    if tag.get('named_features'):
                        out.write('    Named features: ' + ', '.join(tag['named_features']) + '\n')
                    for ligand in tag.get('ligand_annotations', []):
                        out.write('    Native ligand: ' + display(', '.join(ligand['ligands'])) +
                                  ' | IDs: ' + display(', '.join(ligand['ligand_ids'])) +
                                  ' | Locator: ' + display(ligand['native_locator']) + '\n')
                    if tag.get('ligand_status') and not tag.get('ligand_annotations'):
                        out.write('    Ligand qualification: ' + tag['ligand_status'] + '\n')
                    if tag['spatially_contained_in']:
                        out.write(f"    Spatially contained in: {', '.join(tag['spatially_contained_in'])}\n")
                    for source in tag['provenance']:
                        out.write(f"    Source: {display(source['source'])} | {display(source['native_accession'])} | {display(source['evidence_tier'])} | Release: {display(source['source_release'] or 'not recorded')}\n")
                out.write('Region membership does not establish the function of an individual residue.\n')
        if row['region_panel_comparison'] == 'DIFFERENT_OR_ADDITIONAL_ATLAS_METADATA':
            out.write('Region note: exact Atlas lookup differs from or adds to the original panel summary; original metadata retained in JSONL/CSV.\n')
        if row['region_benchmark_status']:
            out.write(f"Regional benchmark status: {display(row['region_benchmark_status'])}\n")
        if row['regional_benchmarks']:
            metrics = json.loads(row['regional_benchmarks'])
            if metrics:
                out.write('\nREGIONAL BENCHMARKS (cohort-level, not individual confidence)\n')
                for b in metrics:
                    out.write(f"  {display(b['region'])} | {display(b['mode'])} | {display(b['cohort'])} | n={b['n']} (positive={b['positive']}, negative={b['negative']})\n")
                    if b['low_support']:
                        out.write('    Insufficient class support for reliable performance.\n')
                        continue
                    labels = (('sensitivity','Sensitivity'), ('specificity','Specificity'),
                              ('accuracy','Accuracy'), ('balanced_accuracy','Balanced accuracy'),
                              ('mcc','MCC'), ('f1','F1'), ('auroc','AUROC'), ('auprc','AUPRC'))
                    out.write('    ' + ' | '.join(f"{label}: {display(b.get(k))}" for k,label in labels) + '\n')
                out.write('Region groups overlap; named-domain metrics apply to cohorts, not individual residues.\n')
        if row['mane_crossrefs']:
            out.write(f"MANE cross-references: {display(row['mane_crossrefs'])}\n")
        if row['uniprot_crossrefs']:
            out.write(f"UniProt cross-references: {display(row['uniprot_crossrefs'])}\n")
        if row['model_score'] is None:
            out.write(f"Model status: {display(row['model_status'])}\n")
        if row['missing_features']:
            out.write(f"Missing features: {display(row['missing_features'])}\n")
        out.write('\n' + f"{'Feature':24} {'Score':>16}\n" + '-' * 78 + '\n')
        for f in features:
            out.write(f"{f:24} {display(row[f]):>16}\n")


def write_reports(records, features, parent):
    """Publish a unique complete run directory only after all exports succeed."""
    parent = Path(parent)
    parent.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    tmp = Path(tempfile.mkdtemp(prefix='.partial-' + stamp + '-', dir=parent))
    final = tmp.with_name('run_' + tmp.name[len('.partial-'):])
    counts = dict(queries=0, missense_contexts=0, scored_contexts=0, csv_rows=0)
    try:
        with (tmp/'results.jsonl').open('w', encoding='utf-8', newline='\n') as raw, \
             (tmp/'results.csv').open('w', encoding='utf-8-sig', newline='') as tab, \
             (tmp/'summary.txt').open('w', encoding='utf-8', newline='\n') as txt:
            writer = csv.DictWriter(tab, fieldnames=columns(features), delimiter=';')
            writer.writeheader()
            txt.write('MVaPRed | GRCh38 | Variant Prediction Report\n')
            for rec in records:
                raw.write(json.dumps(rec, allow_nan=False, separators=(',', ':')) + '\n')
                rows = list(flat_rows(rec, features))
                for row in rows:
                    writer.writerow({k: csv_value(row.get(k)) for k in writer.fieldnames})
                    counts['csv_rows'] += 1
                    counts['missense_contexts'] += row['consequence'] == 'missense'
                    counts['scored_contexts'] += row['model_score'] is not None
                counts['queries'] += 1
                write_text(txt, rec, rows, features)
            txt.write('\n' + '=' * 78 + '\nRun totals: ' + ', '.join(f'{k}={v}' for k,v in counts.items()) + '\n')
        tmp.rename(final)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return final, counts
