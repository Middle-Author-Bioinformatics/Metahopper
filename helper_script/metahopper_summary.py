#!/usr/bin/env python3
"""Summarize saved MetaHopper runs as tables and a portable local report."""
from __future__ import annotations
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import argparse
import csv
import html
import json
import zipfile

from helper_script.metahopper_report import RunLayout, collect_bins, collect_annotation_rows
from helper_script._internal.metahopper_pathway_view import collect_pathways

SAMPLE_FIELDS = ['sample', 'run_status', 'version', 'bins', 'bins_with_quality', 'annotated_bins', 'pathway_status', 'note']
BIN_FIELDS = ['sample', 'rank', 'bin', 'total_length_bp', 'num_contigs', 'N50', 'GC_percent', 'completeness_percent', 'contamination_percent', 'annotation_status']
PATHWAY_FIELDS = ['sample', 'rank', 'bin', 'pathway', 'panel_percent', 'panel_status', 'route_status', 'source_state']


def collect(runs, rank='genus'):
    if len({p.name for p in runs}) != len(runs): raise ValueError('Sample output folder names must be unique')
    samples, bins, pathways = [], [], []
    for run in runs:
        manifest_path = run / 'run.json'
        manifest = json.loads(manifest_path.read_text()) if manifest_path.is_file() else {}
        sample = dict(sample=run.name, run_status=manifest.get('status', 'unknown'), version=manifest.get('version', ''),
                      bins=0, bins_with_quality=0, annotated_bins=0, pathway_status='unavailable', note='')
        samples.append(sample)
        if not (run / 'final/bins').is_dir():
            sample['note'] = 'No saved final bins'; continue
        layout = RunLayout(run, 'final')
        annotations = {(r.get('rank'), r.get('bin')): r for r in collect_annotation_rows(layout)}
        for row in collect_bins(layout, True):
            if row['rank'] != rank: continue
            item = dict(row, sample=run.name, annotation_status=annotations.get((rank, row['bin']), {}).get('status', 'not_run'))
            bins.append({key: item.get(key) for key in BIN_FIELDS})
            sample['bins'] += 1
            sample['bins_with_quality'] += row.get('completeness_percent') is not None
            sample['annotated_bins'] += item['annotation_status'] == 'completed'
        try:
            data = collect_pathways(layout, rank)
            if data:
                sample['pathway_status'] = 'available' if not data['warnings'] else 'available_with_warnings'
                sample['note'] = '; '.join(data['warnings'])
                for row in data['summary']:
                    pathways.append(dict(sample=run.name, rank=rank, bin=row['bin_id'], **{key: row.get(key) for key in PATHWAY_FIELDS[3:]}))
        except (OSError, ValueError, KeyError, TypeError) as exc:
            sample['note'] = 'Pathway results unavailable: ' + str(exc)
        if sample['run_status'] != 'completed':
            sample['note'] = 'Run is not completed; values are saved/intermediate results. ' + sample['note']
    return dict(schema='metahopper-run-summary-1', rank=rank, samples=samples, bins=bins, pathways=pathways,
                note='Saved metrics only. Empty quality is unassessed, not zero. Pathway panel completion is not demonstrated metabolic function. Taxonomic partitions can contain multiple genomes; do not add sizes across nested ranks.')


def write_tsv(path, rows, fields):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)


def render_table(title, rows, fields):
    esc = lambda value: html.escape('' if value is None else str(value))
    return ('<h2>' + esc(title) + '</h2><div class="scroll"><table><thead><tr>' +
            ''.join('<th>' + esc(k.replace('_', ' ')) + '</th>' for k in fields) + '</tr></thead><tbody>' +
            ''.join('<tr>' + ''.join('<td>' + esc(row.get(k)) + '</td>' for k in fields) + '</tr>' for row in rows) +
            '</tbody></table></div>')


def write_outputs(data, output):
    output.mkdir(parents=True, exist_ok=True)
    files = [('sample_summary.tsv', data['samples'], SAMPLE_FIELDS), ('bin_summary.tsv', data['bins'], BIN_FIELDS),
             ('pathway_summary.tsv', data['pathways'], PATHWAY_FIELDS)]
    for name, rows, fields in files: write_tsv(output / name, rows, fields)
    (output / 'summary.json').write_text(json.dumps(data, indent=2) + '\n')
    content = ('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
               '<title>MetaHopper run summary</title><style>body{font:15px system-ui;color:#183c42;margin:30px;background:#f7faf9}'
               'h1{font-size:28px}h2{margin-top:30px}.scroll{overflow:auto;max-height:65vh;background:white;border:1px solid #ccd9dc}'
               'table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:9px 12px;text-align:left;border-bottom:1px solid #e1e8e9}'
               'th{position:sticky;top:0;background:#e5efec}td{vertical-align:top}a{color:#287f79}p{max-width:1000px;line-height:1.5}</style>'
               '<h1>MetaHopper — run summary</h1><p>' + html.escape(data['note']) + '</p><p>' +
               ' · '.join('<a download href="' + name + '">' + name + '</a>' for name, _, _ in files) + '</p>')
    content += render_table('Samples', data['samples'], SAMPLE_FIELDS)
    content += render_table('Saved ' + data['rank'] + ' bins', data['bins'], BIN_FIELDS)
    content += render_table('Saved HMM pathway panels', data['pathways'], PATHWAY_FIELDS)
    (output / 'metahopper_summary.html').write_text(content + '</html>')
    with zipfile.ZipFile(output / 'metahopper_summary.zip', 'w', zipfile.ZIP_DEFLATED) as archive:
        for name in ['metahopper_summary.html', 'summary.json', *[item[0] for item in files]]:
            archive.write(output / name, name)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--source', type=Path, help='Parent of sample output folders')
    source.add_argument('--run', action='append', type=Path, help='One saved run; repeat to choose samples explicitly')
    parser.add_argument('--rank', choices=['phylum', 'class', 'order', 'family', 'genus', 'species'], default='genus')
    parser.add_argument('-o', '--output', type=Path, required=True)
    args = parser.parse_args(argv)
    runs = args.run or sorted(p for p in args.source.iterdir() if p.is_dir() and ((p / 'run.json').is_file() or (p / 'final/bins').is_dir()))
    if not runs: raise ValueError('No saved runs found')
    for path in runs:
        if not path.is_dir(): raise ValueError('Run directory missing: ' + str(path))
    data = collect([p.resolve() for p in runs], args.rank)
    write_outputs(data, args.output)
    print('Run summary: ' + str(args.output / 'metahopper_summary.zip'))
    return 0


if __name__ == '__main__':
    try: raise SystemExit(main())
    except (OSError, ValueError) as exc: raise SystemExit('ERROR: ' + str(exc))
