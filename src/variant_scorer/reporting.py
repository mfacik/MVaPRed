"""Human-readable and machine-readable exports. Standard library only."""
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import tempfile

from .score_scale import display_fields
from .model_names import model_name, evidence_name
from .report_regions import compact_regions, compact_metrics, region_text, metric_name, metrics_text

# Transcript, protein, and substitution fields copied from each context
IDENTITY = ('gene', 'gene_id', 'hgnc', 'role', 'refseq_transcript', 'refseq_protein',
            'ensembl_transcript', 'ensembl_protein', 'strand', 'exon', 'cds_offset_0based',
            'wt_codon', 'alt_codon', 'change', 'consequence')
# Short labels for CSV/text display of model classifications
LABELS = {k: 'P/LP' for k in ('P_LP_LIKE', 'LP_P')}
LABELS.update({k: 'B/LB' for k in ('B_LB_LIKE', 'B_LB')})


def columns(features):
    # Fixed CSV column order followed by dynamic feature score columns
    return ('rsid', 'chromosome', 'position_1based', 'ref', 'alt', 'gene', 'gene_id',
            'change', 'protein_position', 'role', 'refseq_transcript', 'refseq_protein',
            'ensembl_transcript', 'ensembl_protein', 'exon', 'consequence',
            'normalized_score', 'normalized_threshold', 'model_score', 'classification', 'model_mode', 'threshold', 'available_features',
            'missing_features', 'evidence', 'evidence_lr', 'evidence_lr_ci95',
            'evidence_extrapolation', *features, 'region_annotation_status',
            'region_annotations', 'regional_benchmark_cohort', 'regional_benchmark_mode', 'regional_benchmarks', 'query_status', 'input', 'reason')


def flat_rows(record, features):
    # Build base record metadata (variant key, rsID, provenance hashes)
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
        row['model_mode'] = model_name(m.get('mode'))
        row.update(display_fields(m))
        for k in ('evidence', 'evidence_lr', 'evidence_support_count', 'evidence_support_groups', 'evidence_extrapolation', 'evidence_interpretation'):
            row[k] = m.get(k)
        row['evidence'] = evidence_name(m.get('evidence'))
        for k in ('evidence_lr_ci95', 'evidence_interval'):
            row[k] = json.dumps(m[k]) if m.get(k) is not None else None
        row['protein_position'] = ctx.get('protein_position')
        row['region_annotation_status'] = ctx.get('region_annotation_status')
        if ctx.get('consequence') == 'missense' and not row['region_annotation_status']:
            row['region_annotation_status'] = 'REGION_METADATA_UNAVAILABLE'
        # Summarize regions and cohort benchmarks for flat export and text reuse checks
        regions = compact_regions(ctx)
        metrics = compact_metrics(ctx, regions)
        row['region_annotations'] = ' ; '.join(region_text(t) for t in regions)
        row['regional_benchmarks'] = metrics_text(metrics)
        row['regional_benchmark_cohort'] = 'Expanded temporal C' if metrics else None
        row['regional_benchmark_mode'] = model_name(metrics[0]['mode']) if metrics else None
        row['_regions'] = regions
        row['_metrics'] = metrics
        row['_region_status'] = ctx.get('region_detail_status', ctx.get('region_annotation_status'))
        row['_protein_identity'] = (ctx.get('ensembl_protein'), ctx.get('protein_sha256'),
                                    ctx.get('protein_position'))
        row['_coarse_region_groups'] = ctx.get('region_groups', [])
        row['_provisional_count'] = sum(t['verification'] == 'PROVISIONAL'
                                        for t in ctx.get('region_tags', []))
        # Fill per-feature scores and mark missing missense scores explicitly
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
    # Format values safely for plain-text report lines
    if value is None:
        return '-'
    if isinstance(value, float):
        return format(value, '.8g')
    # Keep free-form input on one report line.
    return str(value).replace('\r', r'\r').replace('\n', r'\n').replace('\t', r'\t')


def write_text(out, record, rows, features, seen):
    # Write header and status lines for one variant record
    first = rows[0]
    key = ':'.join(str(x) for x in record['query']) if 'query' in record else display(first['input'])
    out.write('\n' + '=' * 78 + '\n')
    out.write(f"Variant: {key} | rsID: {display(first['rsid'])}\n")
    if first['query_status'] != 'MISSENSE_CONTEXTS':
        out.write(f"Status: {display(first['query_status'])}\n")
    if first['reason']:
        out.write(f"Reason: {display(first['reason'])}\n")
    # Write per-context scores, evidence flags, and regional summaries
    for row in rows:
        if row['consequence'] is None:
            continue
        out.write(f"\n{display(row['gene'] or row['gene_id'])} | {display(row['change'])} | {display(row['role'])}\n")
        out.write(f"Transcript: {display(row['refseq_transcript'])} | Protein: {display(row['refseq_protein'] or row['ensembl_protein'])} | Exon: {display(row['exon'])}\n")
        if row['wt_codon'] or row['alt_codon']:
            out.write(f"Codon: {display(row['wt_codon'])} -> {display(row['alt_codon'])}\n")
        if row['model_status'] is None:
            out.write(f"Consequence: {display(row['consequence'])}\n")
            continue
        out.write(f"MVaPRed score (0–100): {display(row['normalized_score'])} | Threshold: {display(row['normalized_threshold'])}\n")
        out.write(f"Calibrated score (0–1): {display(row['model_score'])} | Threshold: {display(row['threshold'])}\n")
        out.write(f"Prediction: {display(row['classification'])} | Model: {display(row['model_mode'])} | Scores: {display(row['available_features'])}/{len(features)}\n")
        if row['evidence'] and row['model_mode'] != model_name('LEGACY'):
            evidence = row['evidence']
            out.write(f"Evidence: {evidence} | LR: {display(row['evidence_lr'])}\n")
            if row['evidence_interpretation'] == 'BINARY_AND_EVIDENCE_DISAGREE':
                out.write('Evidence and prediction disagree.\n')
        if row['evidence_extrapolation']:
            out.write('Evidence outside observed calibration range.\n')
        if row['model_score'] is None:
            out.write(f"Model status: {display(row['model_status'])}\n")
        if row['missing_features']:
            out.write(f"Missing features: {display(row['missing_features'])}\n")
        # Keep the native values visible without mixing them with regional statistics.
        out.write('\n' + f"{'Feature':24} {'Score':>16}\n")
        for f in features:
            out.write(f"{f:24} {display(row[f]):>16}\n")
        regions, metrics = row['_regions'], row['_metrics']
        ident = row['_protein_identity']
        # Reuse only identical protein-version/sequence/residue and report content.
        fingerprint = (ident, row['region_annotations'], row['regional_benchmarks'],
                       row['_provisional_count'], row['_region_status'], tuple(row['_coarse_region_groups']),
                       metrics[0]['mode'] if metrics else None)
        out.write('\nREGIONAL AND FUNCTIONAL ANNOTATIONS\n')
        if all(ident) and fingerprint in seen:
            out.write(f"Same annotations and regional metrics as {seen[fingerprint]}.\n")
            continue
        if all(ident):
            seen[fingerprint] = key + ' ' + display(row['change'])
        if row['_region_status'] == 'DISABLED_BY_USER':
            out.write('Detailed annotations disabled.\n')
            if row['_coarse_region_groups']:
                out.write('Panel region categories: ' + display(', '.join(row['_coarse_region_groups'])) + '\n')
        elif not regions:
            out.write('No verified functional-region details reported.\n')
            if row['_coarse_region_groups']:
                out.write('Panel region categories: ' + display(', '.join(row['_coarse_region_groups'])) + '\n')
        else:
            for r in regions:
                out.write('  ' + display(region_text(r)) + '\n')
        if row['_provisional_count']:
            out.write(f"Additional unverified overlaps: {row['_provisional_count']} (JSONL).\n")
        if metrics:
            out.write('\nREGIONAL PERFORMANCE | Expanded temporal C cohort | ' + display(model_name(metrics[0]['mode'])) + '\n')
            out.write(f"{'Region':30} {'N':>6} {'Sens.':>8} {'Spec.':>8} {'MCC':>8} {'AUROC':>8}\n")
            for r in metrics:
                out.write(f"{display(metric_name(r)):30} {r['n']:6d} {r['sensitivity']:8.4f} {r['specificity']:8.4f} {r['mcc']:8.4f} {r['auroc']:8.4f}\n")
        elif regions:
            out.write('No reportable matching regional benchmark.\n')


def write_reports(records, features, parent):
    """Publish a unique complete run directory only after all exports succeed."""
    # Create a timestamped temporary directory so partial runs do not pollute parent
    parent = Path(parent)
    parent.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    tmp = Path(tempfile.mkdtemp(prefix='.partial-' + stamp + '-', dir=parent))
    final = tmp.with_name('run_' + tmp.name[len('.partial-'):])
    counts = dict(queries=0, missense_contexts=0, scored_contexts=0, csv_rows=0)
    try:
        # Write JSONL, semicolon-delimited CSV, and summary text in one pass
        with (tmp/'results.jsonl').open('w', encoding='utf-8', newline='\n') as raw, \
             (tmp/'results.csv').open('w', encoding='utf-8-sig', newline='') as tab, \
             (tmp/'summary.txt').open('w', encoding='utf-8', newline='\n') as txt:
            writer = csv.DictWriter(tab, fieldnames=columns(features), delimiter=';')
            writer.writeheader()
            txt.write('MVaPRed | GRCh38 | Research Prediction Report\n')
            seen = {}
            for rec in records:
                raw.write(json.dumps(rec, allow_nan=False, separators=(',', ':')) + '\n')
                rows = list(flat_rows(rec, features))
                for row in rows:
                    writer.writerow({k: csv_value(row.get(k)) for k in writer.fieldnames})
                    counts['csv_rows'] += 1
                    counts['missense_contexts'] += row['consequence'] == 'missense'
                    counts['scored_contexts'] += row['model_score'] is not None
                counts['queries'] += 1
                write_text(txt, rec, rows, features, seen)
            txt.write('\n' + '=' * 78 + '\nRun totals: ' + ', '.join(f'{k}={v}' for k,v in counts.items()) + '\n')
        # Promote the temporary folder to its final run_ name only on success
        tmp.rename(final)
    except BaseException:
        # Remove incomplete outputs before re-raising
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return final, counts
