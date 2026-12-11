"""Audit the saved inputs needed for a gene-content comparison; never run analyses."""
from __future__ import annotations

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
import csv
import io
import json
import math
from pathlib import Path


def inspect_runs(runs, rank='genus', stage='final', bins=(), require_quality=True):
    from helper_script.metahopper_gene_content import named_genus, observations, run_metadata
    from helper_script._internal.metahopper_gene_content_hmm import load_results
    from helper_script.metahopper_report import read_tsv
    if any(not name or Path(name).name != name or name in ('.', '..') for name in (rank, *bins)):
        raise ValueError('Rank and bin names must be single filename components')
    records = run_metadata(runs, rank, stage)
    names = sorted(set(bins) | {name for _, _, metrics in records for name in metrics if named_genus(name)})
    observed = observations(records, rank, names)
    results = load_results(records, rank) if rank == 'genus' else {}
    rows = []

    def add(sample, name, analysis, status, detail, path=''):
        rows.append(dict(sample=sample, bin=name, analysis=analysis, status=status, detail=detail, path=str(path)))

    for run, layout, metrics in records:
        if not metrics:
            add(run.name, '', 'Bin inventory', 'error', 'No recovered bins at the requested rank; check the run path and bin set', layout.bins_dir / rank)
        # collect_bins deliberately reads existing FASTAs only. Also catch files
        # removed from a saved summary, instead of treating them as unrecovered taxa.
        for row in read_tsv(layout.bins_dir / rank / 'summary.tsv'):
            name = row.get('bin') or ''
            if not name or Path(name).name != name or name in ('.', '..'):
                add(run.name, '', 'Bin inventory', 'error', 'Invalid/empty bin identifier in summary.tsv')
            elif named_genus(name) and name not in metrics:
                add(run.name, name, 'Bin FASTA', 'error', 'Bin is listed in summary.tsv but its FASTA is missing', layout.bins_dir / rank / (name + '.fasta'))
        result = results.get(run.name, {})
        data = result.get('data')
        if rank == 'genus' and not data:
            add(run.name, '', 'PathwayGenie', 'error', result.get('error') or 'No readable saved PathwayGenie results', layout.base / 'pathways' / rank)
        if data:
            config = layout.root / data['directory'] / 'config_used.json'
            if not config.is_file():
                add(run.name, '', 'PathwayGenie configuration', 'error', 'config_used.json is missing; assay/model provenance cannot be checked', config)
            if not data['definitions']:
                add(run.name, '', 'PathwayGenie panel', 'error', 'Saved component definitions are empty')
        qc = {r['bin_id']: r for r in data['bins']} if data else {}
        components = {(r['bin_id'], r['component']): r for r in data['components']} if data else {}
        definitions = {r['component']: r for r in data['definitions']} if data else {}
        accepted = {(h['bin_id'], component) for h in data['hits'] if h['status'] == 'accepted'
                    for component in h.get('components', '').split(';') if component} if data else set()
        summaries = {(r['bin_id'], r['pathway']) for r in data['summary']} if data else set()
        for meta, _ in observed:
            if meta['sample'] != run.name:
                continue
            name = meta['bin']
            if not meta['bin_recovered']:
                add(run.name, name, 'Bin inventory', 'not_recovered', 'No bin recovered; this is not a missing annotation or a gene-absence call')
                continue
            if require_quality:
                value = metrics.get(name, {}).get('completeness_percent')
                valid = value is not None and math.isfinite(value) and 0 <= value <= 100
                add(run.name, name, 'CheckM', 'ok' if valid else 'error',
                    f'Saved completeness: {value:g}%' if valid else 'No valid saved completeness score; automatic genus selection could omit this genus', layout.bins_dir / rank / 'summary.tsv')
            add(run.name, name, 'Bakta', 'not_applicable' if meta.get('annotation_applicable') is False else 'ok' if meta['status'] == 'assessed' else 'error',
                meta['annotation_note'], layout.base / 'annotation' / rank / name)
            if rank != 'genus' or not data:
                continue
            current = qc.get(name)
            if not current or current.get('source_state') != 'current' or current.get('status') != 'ok':
                detail = ('Bin missing from saved PathwayGenie assessment' if not current else
                          f"Bin is {current.get('source_state')} / {current.get('status')}: {current.get('error') or ''}")
                add(run.name, name, 'PathwayGenie', 'error', detail, layout.root / data['directory'])
                continue
            problems = []
            for component in definitions:
                row = components.get((name, component))
                if row is None:
                    problems.append(component + ': component evidence row missing')
                elif row['state'] not in ('detected', 'candidate_only', 'not_detected', 'not_assayed', 'fusion_only_not_detected'):
                    problems.append(component + ': unsupported component state ' + row['state'])
                elif (row['state'] == 'detected') != ((name, component) in accepted):
                    problems.append(component + ': component state disagrees with accepted HMM hits')
            for pathway in {r['pathway'] for r in data['definitions']}:
                if (name, pathway) not in summaries:
                    problems.append(pathway + ': pathway summary row missing')
            add(run.name, name, 'PathwayGenie', 'error' if problems else 'ok',
                '; '.join(problems) if problems else 'Finished run, current FASTA checksum, required evidence tables and component calls verified', layout.root / data['directory'])
        if data:
            unsupported = sorted({r['component'] for r in data['definitions'] if r['assay_scope'] != 'targeted'})
            if unsupported:
                add(run.name, '', 'HMM assay coverage', 'limitation',
                    'Panel does not fully assay these components (not missing analyses): ' + ', '.join(unsupported))
    errors = sum(r['status'] == 'error' for r in rows)
    audit = dict(schema='metahopper-gene-content-validation-1', passed=errors == 0, errors=errors,
                 scope='Saved inputs for gene-content matrices at rank ' + rank + '; not every upstream pipeline stage',
                 samples=[r.name for r in runs], rows=rows)
    if not runs:
        audit.update(passed=False, errors=1)
        add('', '', 'Sample discovery', 'error', 'No sample output directories found')
    return dict(records=records, observed=observed, hmm_results=results, validation=audit)


def write_validation(audit, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    (output / 'analysis_validation.json').write_text(json.dumps(audit, indent=2) + '\n')
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=['sample', 'bin', 'analysis', 'status', 'detail', 'path'], delimiter='\t', lineterminator='\n')
    writer.writeheader(); writer.writerows(audit['rows'])
    (output / 'analysis_validation.tsv').write_text(out.getvalue())


def summary(audit):
    lines = [f'Analysis validation: {len(audit["samples"])} samples; {audit["errors"]} errors.']
    for row in audit['rows']:
        if row['status'] == 'error':
            lines.append('  ' + ' / '.join(v for v in (row['sample'], row['bin'], row['analysis']) if v) + ': ' + row['detail'])
    return '\n'.join(lines)
