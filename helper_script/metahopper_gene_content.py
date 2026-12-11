#!/usr/bin/env python3
"""Validate and compare saved MetaHopper annotations/HMMs, or import a gene-content table.

SymCap classifications are preserved as source calls. Annotation-only comparisons
use exact gene symbols and distinguish not detected from confirmed absence.
"""
from __future__ import annotations

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import argparse
import colorsys
import csv
import hashlib
import html
import io
import json
import math
from pathlib import Path

STATES = {'Functional': 'Source-classified functional', 'Putative': 'Uncertain / partial',
          'Pseudogene': 'Flagged pseudogene', 'Absent': 'Source-classified absent',
          'Detected': 'Detected annotation / copies', 'Not detected': 'Not detected in annotation',
          'Not assessed': 'Analysis unavailable', 'Not assayed': 'Outside assay scope',
          'Bin not recovered': 'Bin not recovered', 'Outside Bakta scope': 'Outside Bakta scope',
          'Candidate hit': 'Candidate / review HMM hit'}
NOTE = ('Annotation matches use exact gene symbols, not inferred orthology. Not detected is not evidence of gene loss. '
        'Functional and absent classifications imported from a curated table remain the source authors’ calls. '
        'Taxonomic bins can contain multiple genomes or strains.')


def esc(value):
    return html.escape(str(value), quote=True)


def color(category):
    hue = int(hashlib.sha256(category.encode()).hexdigest()[:8], 16) / 0xffffffff
    return '#%02x%02x%02x' % tuple(round(255 * v) for v in colorsys.hls_to_rgb(hue, .48, .55))


def fill(state, category):
    return {'Absent': '#ffffff', 'Not detected': '#e5eaee', 'Not assessed': '#b7c4ce',
            'Pseudogene': '#c99a35', 'Putative': '#9d83b4', 'Detected': '#287f79', 'Functional': '#205f5a', 'Not assayed': '#e5d9c5', 'Bin not recovered': '#f2f4f5', 'Outside Bakta scope': '#e5d9c5', 'Candidate hit': '#7a9cbd'}.get(state, color(category))


def read_panel(path):
    if path is None:
        return []
    with path.open(newline='', encoding='utf-8-sig') as handle:
        reader = csv.DictReader(handle, delimiter='\t' if path.suffix.lower() == '.tsv' else ',')
        if not reader.fieldnames or 'gene_name' not in reader.fieldnames:
            raise ValueError('Gene panel needs a gene_name column; optional gene_type and funct_category')
        genes = [dict(id=(r.get('gene_name') or '').strip(), type=r.get('gene_type') or 'gene',
                      category=r.get('funct_category') or 'Unassigned') for r in reader]
    if any(not g['id'] for g in genes) or len({g['id'] for g in genes}) != len(genes):
        raise ValueError('Gene panel has empty or duplicate gene names')
    return genes


def import_symcap(path):
    with path.open(newline='', encoding='utf-8-sig') as handle:
        rows = list(csv.reader(handle))
    if not rows or rows[0][:3] != ['gene_name', 'gene_type', 'funct_category']:
        raise ValueError('Expected SymCap columns gene_name,gene_type,funct_category,GENOME,...')
    # The published tables have a trailing empty column. Interior empty IDs are errors.
    header = rows[0][:]
    while header and not header[-1].strip():
        header.pop()
    genomes = [dict(id=g.strip(), sample=g.strip(), bin='', status='imported') for g in header[3:]]
    if not genomes or any(not g['id'] for g in genomes) or len({g['id'] for g in genomes}) != len(genomes):
        raise ValueError('Missing or duplicate genome identifiers')
    genes, matrix = [], [[] for _ in genomes]
    for number, row in enumerate(rows[1:], 2):
        if not row or not any(row):
            continue
        if len(row) < len(header) or any(v.strip() for v in row[len(header):]):
            raise ValueError(f'Row {number} has the wrong number of columns')
        gene = dict(id=row[0].strip(), type=row[1].strip(), category=row[2].strip() or 'Unassigned')
        if not gene['id'] or gene['id'] in {g['id'] for g in genes}:
            raise ValueError(f'Empty or duplicate gene name at row {number}')
        genes.append(gene)
        for i, raw in enumerate(row[3:len(header)]):
            raw = raw.strip()
            copies = None
            if raw.isdecimal() and gene['type'].lower() == 'trna':
                copies = int(raw)
                state = 'Detected' if copies else 'Absent'
            else:
                state = raw or 'Not assessed'
                if state not in STATES:
                    raise ValueError(f'Unknown gene status {raw!r} at row {number}, genome {genomes[i]["id"]}')
            matrix[i].append(dict(state=state, copies=copies, evidence=f'{path.name}: {raw or "blank / unassessed"}'))
    return dict(schema='metahopper-gene-content-1', mode='curated-table', genes=genes, genomes=genomes,
                matrix=matrix, note=NOTE, source_sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def named_genus(name):
    """Exclude taxonomic fallback labels generated at the genus partition level."""
    lower = name.casefold()
    return (lower not in ('unclassified', 'unbinned', 'unassigned')
            and not lower.startswith('unclassified_')
            and not lower.endswith(('_bacterium', '_archaeon', '_eukaryote', '_virus', '_sp.')))


def run_metadata(runs, rank, stage):
    from helper_script.metahopper_report import RunLayout, collect_bins
    if len({p.name for p in runs}) != len(runs):
        raise ValueError('Run folder names must be unique within a comparison')
    records = []
    for run in runs:
        missing_final = stage == 'final' and not (run / 'final/bins').is_dir()
        layout = RunLayout(run, 'preliminary' if missing_final else stage)
        if missing_final:
            # Keep interrupted samples in the audit. Never fall back to their
            # preliminary bins when a final comparison was requested.
            layout.stage, layout.base, layout.bins_dir = 'final', run / 'final', run / 'final/bins'
        records.append((run, layout, {r['bin']: r for r in collect_bins(layout, False) if r['rank'] == rank}))
    return records


def observations(records, rank, bins):
    from helper_script._internal.metahopper_annotation_view import collect_features
    from helper_script.metahopper_graph import fasta
    from helper_script.metahopper_report import collect_annotation_rows
    observed = []
    for run, layout, metrics in records:
        summaries = [r for r in collect_annotation_rows(layout) if r.get('rank') == rank and r.get('bin') in bins]
        summary_by_bin = {r['bin']: r for r in summaries}
        features = {b['bin']: b for b in collect_features(layout, summaries)['bins']}
        for name in bins:
            path = layout.bins_dir / rank / (name + '.fasta')
            item = features.get(name)
            assessed = bool(path.is_file() and item and not item['error'])
            reason = ('Current saved annotation' if assessed else
                      'Bin not recovered in this sample; no gene-absence inference' if not path.is_file() else
                      str(item.get('error') or 'No current completed annotation for this bin') if item else
                      'No current completed annotation for this bin')
            if not assessed and path.is_file() and name in summary_by_bin:
                summary = summary_by_bin[name]
                reason += '; ' + str(summary.get('status')) + ': ' + str(summary.get('reason') or summary.get('error') or '')
            applicable = True
            if path.is_file() and summary_by_bin.get(name, {}).get('status') == 'skipped':
                # Accept only an explicit non-bacterial scope skip verified
                # against this FASTA. Unknown taxonomy and other skips need action.
                try:
                    modules_path = layout.base / 'annotation' / rank / name / 'modules.json'
                    if not modules_path.resolve().is_relative_to(layout.root.resolve()):
                        raise ValueError('Annotation metadata points outside its run')
                    modules = json.loads(modules_path.read_text())
                    skipped = modules.get('bakta', {})
                    domains = skipped.get('reason', '').removeprefix('Bakta requires bacterial bins; observed domains: ').split(',')
                    if (skipped.get('status') == 'skipped'
                            and skipped.get('reason', '').startswith('Bakta requires bacterial bins; observed domains: ')
                            and set(domains) <= {'Archaea', 'Eukaryota', 'Viruses'}
                            and modules.get('input_sha256') == hashlib.sha256(path.read_bytes()).hexdigest()):
                        applicable = False
                except (OSError, ValueError, TypeError, AttributeError):
                    pass
            gene_hits = {}
            if assessed:
                for row, detail in zip(item['features'], item['details']):
                    gene = row[1].strip()
                    if gene:
                        # Hover evidence needs identifiers and flags, not embedded DNA/proteins.
                        compact = {k: v for k, v in detail.items() if k not in ('aa', 'nt')}
                        gene_hits.setdefault(gene, []).append((row, compact))
            quality = metrics.get(name, {})
            meta = dict(id=run.name + '/' + name, sample=run.name, bin=name,
                        status='assessed' if assessed else 'not assessed', annotation_note=reason,
                        bin_recovered=path.is_file(),
                        annotation_applicable=applicable,
                        completeness_percent=quality.get('completeness_percent'),
                        contamination_percent=quality.get('contamination_percent'),
                        length_bp=quality.get('total_length_bp'), gc_percent=quality.get('GC_percent'),
                        cds=None, contigs=quality.get('num_contigs'), source='saved Bakta annotation')
            if path.is_file():
                if not path.resolve().is_relative_to(layout.root.resolve()):
                    raise ValueError(f'Bin points outside its run: {name}')
                if meta['length_bp'] is None or meta['gc_percent'] is None or meta['contigs'] is None:
                    bp = gc = contigs = 0
                    for _, seq in fasta(path):
                        bp += len(seq); gc += seq.upper().count('G') + seq.upper().count('C'); contigs += 1
                    meta.update(length_bp=bp, gc_percent=100 * gc / bp if bp else None, contigs=contigs)
            if assessed:
                meta['cds'] = sum(row[3] == 'cds' for row in item['features'])
            observed.append((meta, gene_hits))
    return observed


def comparison(observed, panel=()):
    discovered = {}
    for meta, hits in observed:
        for name, calls in hits.items():
            row = calls[0][0]
            discovered.setdefault(name, dict(id=name, type=row[3], category='Unassigned', product=row[2]))
    genes = list(panel) or [discovered[k] for k in sorted(discovered)]
    matrix = []
    for meta, hits in observed:
        cells = []
        for gene in genes:
            calls = hits.get(gene['id'], [])
            evidence_hits = []
            if meta.get('bin_recovered') is False:
                state, evidence = 'Bin not recovered', meta['annotation_note']
            elif meta.get('annotation_applicable') is False:
                state, evidence = 'Outside Bakta scope', meta['annotation_note']
            elif meta['status'] != 'assessed':
                state, evidence = 'Not assessed', meta['annotation_note']
            elif not calls:
                state, evidence = 'Not detected', 'No exact gene-symbol match; no absence or orthology inference'
            else:
                if all(d['pseudogene'] is True for _, d in calls):
                    state = 'Pseudogene'
                elif all(d['truncated'] or d['pseudogene'] is True for _, d in calls):
                    state = 'Putative'
                else:
                    state = 'Detected'
                evidence = '; '.join(f'{r[0]} {r[4]}:{r[5]}-{r[6]} {r[7]} {d["pseudogene_note"] or d["truncated"] or r[2]}' for r, d in calls)
                evidence_hits = [dict(locus=r[0], product=r[2], contig=r[4], start=r[5], end=r[6], strand=r[7],
                                      references=r[8], **d) for r, d in calls]
            cells.append(dict(state=state, copies=len(calls) if calls else None, evidence=evidence, hits=evidence_hits))
        matrix.append(cells)
    return dict(schema='metahopper-gene-content-1', mode='annotation-symbols', genes=genes,
                genomes=[m for m, _ in observed], matrix=matrix, note=NOTE)


def from_runs(runs, rank='genus', bins=(), stage='final', panel=()):
    if any(not p or Path(p).name != p or p in ('.', '..') for p in [rank, *bins]):
        raise ValueError('Rank and bin names must be single filename components')
    records = run_metadata(runs, rank, stage)
    names = list(bins) or sorted({name for _, _, metrics in records for name in metrics})
    data = comparison(observations(records, rank, names), panel)
    if not data['genomes'] or not data['genes']:
        raise ValueError('No comparable bins or named genes. Supply a panel or complete the saved bin annotations first.')
    return data


def build_cohort(runs, bins=(), minimum=20, stage='final', panel=(), _inputs=None):
    """Select a genus once by its best saved CheckM score; retain all sample rows."""
    if not math.isfinite(minimum) or not 0 <= minimum <= 100:
        raise ValueError('Minimum completeness must be between 0 and 100')
    if any(not n or Path(n).name != n or n in ('.', '..') for n in bins):
        raise ValueError('Bin names must be single filename components')
    records = _inputs['records'] if _inputs else run_metadata(runs, 'genus', stage)
    names = sorted(set(bins) or {name for _, _, metrics in records for name in metrics})
    selection, selected = [], []
    for name in names:
        values = [(run.name, metrics.get(name, {}).get('completeness_percent')) for run, _, metrics in records]
        scores = [(sample, value) for sample, value in values if value is not None and math.isfinite(value) and 0 <= value <= 100]
        best = max((v for _, v in scores), default=None)
        qualifies = bool(bins) or (named_genus(name) and best is not None and best > minimum)
        reason = ('Explicitly selected' if bins else 'Qualifies' if qualifies else
                  'Higher-rank fallback or unclassified bin' if not named_genus(name) else
                  'No saved completeness estimate' if best is None else f'No sample exceeds {minimum:g}% completeness')
        item = dict(bin=name, included=qualifies, best_completeness=best,
                    qualifying_samples=[sample for sample, value in scores if value > minimum], reason=reason)
        selection.append(item)
        if qualifies: selected.append(name)
    if not selected:
        raise ValueError(f'No named genus has saved CheckM completeness >{minimum:g}%. Run CheckM, or use --bins to select a comparison explicitly.')
    observed = _inputs['observed'] if _inputs else observations(records, 'genus', selected)
    from helper_script._internal.metahopper_gene_content_hmm import load_results, comparison as hmm_comparison
    hmm_results = _inputs['hmm_results'] if _inputs else load_results(records)
    comparisons = []
    for name in selected:
        data = comparison([(meta, hits) for meta, hits in observed if meta['bin'] == name], panel)
        item = next(row for row in selection if row['bin'] == name)
        comparisons.append(dict(key=name, label=name.replace('_', ' '), data=data, hmm=hmm_comparison(data, hmm_results), **item))
    return dict(schema='metahopper-gene-content-cohort-1', mode='dual-evidence-cohort', rank='genus',
                minimum_completeness=minimum, selection_mode='explicit' if bins else 'best-sample-completeness',
                samples=[p.name for p in runs], comparisons=comparisons, selection=selection, note=NOTE,
                **({'validation': _inputs['validation']} if _inputs else {}))


def order_columns(data, by_category=True, exclude_trna=False, exclude_uncharacterized=False):
    indices = [i for i, g in enumerate(data['genes']) if (not exclude_trna or g['type'].lower() != 'trna')
               and (not exclude_uncharacterized or g['category'].lower() not in ('not_yet_classified', 'hypothetical', 'unknown'))]
    if by_category:
        indices.sort(key=lambda i: (data['genes'][i]['category'].lower(), i))
    return dict(data, genes=[data['genes'][i] for i in indices], matrix=[[row[i] for i in indices] for row in data['matrix']])


def state_label(data, state):
    if data.get('mode') == 'pathway-hmm':
        return {'Detected': 'Accepted HMM hit', 'Not detected': 'No qualifying HMM hit'}.get(state, STATES[state])
    return STATES[state]


def matrix_svg(data, title='Gene-content comparison'):
    genes, genomes = data['genes'], data['genomes']
    cw, rh = 14, 26
    left = max(210, min(650, max((len(g['id']) for g in genomes), default=20) * 7 + 20))
    top = max(180, min(420, max((len(g['id']) for g in genes), default=10) * 7 + 60))
    width = max(1100, left + cw * len(genes) + 35)
    categories = [c for c in dict.fromkeys(g['category'] for g in genes) if c != 'Unassigned']
    legends = [('State: ' + state_label(data, state), fill(state, 'Unassigned')) for state in STATES
               if any(cell['state'] == state for row in data['matrix'] for cell in row)]
    legends += [('Category: ' + c, color(c)) for c in categories]
    positions, lx, ly = [], 15, top + rh * len(genomes) + 28
    for label, shade in legends:
        item_width = len(label) * 6 + 36
        if lx + item_width > width - 15: lx, ly = 15, ly + 24
        positions.append((lx, ly, label, shade)); lx += item_width
    height = ly + 85
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-label="{esc(title)}">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="15" y="28" font-family="sans-serif" font-size="18">{esc(title)}</text>']
    for j, gene in enumerate(genes):
        x = left + j * cw
        if gene['category'] != 'Unassigned':
            parts.append(f'<rect x="{x}" y="{top-12}" width="{cw}" height="8" fill="{color(gene["category"])}"><title>{esc(gene["category"])}</title></rect>')
        parts.append(f'<text transform="translate({x+10},{top-18}) rotate(-90)" font-family="sans-serif" font-size="10">{esc(gene["id"])}</text>')
    for i, (genome, row) in enumerate(zip(genomes, data['matrix'])):
        y = top + i * rh
        parts.append(f'<text x="{left-8}" y="{y+17}" text-anchor="end" font-family="sans-serif" font-size="11">{esc(genome["id"])}</text>')
        for j, (gene, cell) in enumerate(zip(genes, row)):
            x, state = left + j * cw, cell['state']
            tip = f'{genome["id"]} | {gene["id"]} | {state_label(data, state)} | {cell["evidence"]}'
            parts.append(f'<g><title>{esc(tip)}</title><rect x="{x+1}" y="{y+1}" width="{cw-2}" height="{rh-3}" fill="{fill(state,gene["category"])}" stroke="#cbd5e1" stroke-width=".4"/>')
            if state in ('Putative', 'Not assessed'):
                parts.append(f'<path d="M{x+2},{y+rh-3} L{x+cw-2},{y+2}" stroke="#536675" stroke-width="1"/>')
            if (cell.get('copies') or 0) > 1:
                parts.append(f'<text x="{x+cw/2}" y="{y+16}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="white">{cell["copies"]}</text>')
            parts.append('</g>')
    if not genes:
        message = 'No saved PathwayGenie HMM definitions are available.' if data.get('mode') == 'pathway-hmm' else 'No current named-gene annotations are available.'
        parts.append(f'<text x="{left}" y="{top-28}" font-family="sans-serif" font-size="13">{message}</text>')
    for x, y, label, shade in positions:
        parts.append(f'<rect x="{x}" y="{y-10}" width="12" height="12" fill="{shade}" stroke="#b7c4ce"/><text x="{x+18}" y="{y}" font-family="sans-serif" font-size="10">{esc(label)}</text>')
    parts.append(f'<text x="15" y="{height-40}" font-family="sans-serif" font-size="11">Not detected means no accepted HMM evidence or annotation match for this view; it does not establish biological absence.</text>')
    parts.append(f'<text x="15" y="{height-20}" font-family="sans-serif" font-size="11">See the HTML/TSV for the evidence source, model calls and completeness.</text></svg>')
    return ''.join(parts)


def cohort_svg(data, title, basis='annotation'):
    import xml.etree.ElementTree as ET
    plots, height, width = [], 0, 1100
    for item in data['comparisons']:
        plot = ET.fromstring(matrix_svg(item.get('hmm', item['data']) if basis == 'hmm' else item['data'], title + ' / ' + item['label']))
        w, h = int(plot.attrib['width']), int(plot.attrib['height'])
        plot.set('x', '0'); plot.set('y', str(height))
        plots.append(ET.tostring(plot, encoding='unicode')); height += h + 20; width = max(width, w)
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">' + ''.join(plots) + '</svg>'


def long_tsv(data, basis='annotation'):
    if 'comparisons' in data:
        tables = [long_tsv(item.get('hmm', item['data']) if basis == 'hmm' else item['data']) for item in data['comparisons']]
        return tables[0] + ''.join(table.split('\n', 1)[1] for table in tables[1:]) if tables else ''
    out = io.StringIO()
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(['genome', 'sample', 'bin', 'gene_name', 'gene_type', 'funct_category', 'status', 'copies', 'evidence'])
    for genome, row in zip(data['genomes'], data['matrix']):
        for gene, cell in zip(data['genes'], row):
            writer.writerow([genome['id'], genome.get('sample', ''), genome.get('bin', ''), gene['id'], gene['type'], gene['category'], cell['state'], cell['copies'], cell['evidence']])
    return out.getvalue()


def report_html(data, svg, title):
    """Self-contained responsive view; the source JSON also supports later embedding."""
    css = (_Path(__file__).resolve().parent / '_internal/metahopper_gene_content.css').read_text()
    js = (_Path(__file__).resolve().parent / '_internal/metahopper_gene_content.js').read_text()
    matrices = [matrix for item in data['comparisons'] for matrix in (item['data'], item.get('hmm', item['data']))] if 'comparisons' in data else [data]
    categories = {g['category'] for matrix in matrices for g in matrix['genes'] if g['category'] != 'Unassigned'}
    payload = json.dumps(dict(data, category_colors={c: color(c) for c in sorted(categories)}),
                         separators=(',', ':'), ensure_ascii=False).replace('<', '\\u003c')
    validation = data.get('validation')
    audit_html = ''
    if validation:
        passed = validation['passed']
        audit_html = ('<section class="validation ' + ('passed' if passed else 'incomplete') + '"><h2>' +
                      ('Analysis validation passed' if passed else 'INCOMPLETE ANALYSES — exported with explicit override') +
                      '</h2><p>' + esc(str(len(validation['samples']))) + ' samples checked; ' + esc(validation['errors']) +
                      ' errors. ' + esc(validation['scope']) + '.</p><details' + ('' if passed else ' open') +
                      '><summary>Sample-by-sample analysis audit</summary><div class="audit-scroll"><table><thead><tr>' +
                      ''.join('<th>' + k + '</th>' for k in ('Sample', 'Bin', 'Analysis', 'Status', 'Details')) +
                      '</tr></thead><tbody>' + ''.join('<tr>' + ''.join('<td>' + esc(row[key]) + '</td>' for key in
                      ('sample', 'bin', 'analysis', 'status', 'detail')) + '</tr>' for row in validation['rows']) +
                      '</tbody></table></div></details></section>')
    return ('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
            '<title>' + esc(title) + '</title><style>' + css + '</style></head><body>'
            '<header class="masthead"><div class="brand">MetaHopper <span>COMPARATIVE GENOMICS</span></div>'
            '<h1>' + esc(title) + '</h1><p>Genes or HMM components across columns. Samples down rows. Evidence behind every cell.</p></header>'
            + audit_html + '<main id="gene-content-app"><noscript>Enable JavaScript to explore this matrix. SVG and TSV exports are available beside this HTML.</noscript></main>'
            '<div id="matrix-tooltip" class="tooltip" role="tooltip" hidden></div>'
            '<script type="application/json" id="data">' + payload + '</script><script>' + js + '</script></body></html>')


def export_plot(data, path, title='Gene-content comparison'):
    """Optional matplotlib export; pipeline/report generation stays dependency-free."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, Patch
    genes, genomes = data['genes'], data['genomes']
    fig, ax = plt.subplots(figsize=(max(10, len(genes) * .105), max(3, len(genomes) * .19 + 2)))
    for i, row in enumerate(data['matrix']):
        for j, (gene, cell) in enumerate(zip(genes, row)):
            state = cell['state']
            ax.add_patch(Rectangle((j, i), .9, .9, facecolor=fill(state, gene['category']),
                                   edgecolor='#cbd5e1', linewidth=.15,
                                   hatch='///' if state in ('Putative', 'Not assessed') else None,
                                   alpha=1))
    ax.set(xlim=(0, len(genes)), ylim=(len(genomes), -1.5))
    ax.set_xticks([i + .45 for i in range(len(genes))], [g['id'] for g in genes], rotation=90, fontsize=5)
    ax.set_yticks([i + .45 for i in range(len(genomes))], [g['id'] for g in genomes], fontsize=6)
    ax.xaxis.tick_top();ax.tick_params(length=0)
    for spine in ax.spines.values():spine.set_visible(False)
    states = [s for s in STATES if any(c['state'] == s for row in data['matrix'] for c in row)]
    ax.legend(handles=[Patch(facecolor=fill(s, 'Unassigned'), edgecolor='#b7c4ce', label=state_label(data, s),
                             hatch='///' if s in ('Putative', 'Not assessed') else None) for s in states],
              loc='upper left', bbox_to_anchor=(0, -.02), ncol=3, fontsize=6)
    fig.suptitle(title, fontsize=11)
    fig.text(.02, .01, 'Not detected ≠ confirmed absent. See the status legend and companion evidence for the source of each call.', fontsize=6)
    fig.savefig(path, bbox_inches='tight', dpi=180)
    plt.close(fig)


def write_outputs(data, output, title='Gene-content comparison', pdf=False, png=False):
    output = Path(output)
    if data.get('validation'):
        from helper_script._internal.metahopper_gene_content_validation import write_validation
        write_validation(data['validation'], output)
    if 'comparisons' in data:
        if not data['comparisons']: raise ValueError('Comparison has no eligible genera')
        output.mkdir(parents=True, exist_ok=True)
        for i, item in enumerate(data['comparisons']):
            slug = ''.join(c if c.isalnum() or c in '-_' else '_' for c in item['key'])[:100]
            folder = output / 'taxa' / (f'{i+1:03d}-' + slug)
            audit = {'validation': data['validation']} if data.get('validation') else {}
            write_outputs(dict(item['data'], **audit), folder, title + ' / ' + item['label'] + ' / Bakta', pdf, png)
            if item.get('hmm'):
                write_outputs(dict(item['hmm'], **audit), folder / 'pathwaygenie', title + ' / ' + item['label'] + ' / PathwayGenie HMMs', pdf, png)
        svg = cohort_svg(data, title)
        (output / 'gene_content_hmm.svg').write_text(cohort_svg(data, title + ' / PathwayGenie HMMs', 'hmm'))
        (output / 'gene_content_hmm.tsv').write_text(long_tsv(data, 'hmm'))
    else:
        if not data['genomes']: raise ValueError('Comparison has no genomes')
        output.mkdir(parents=True, exist_ok=True)
        svg = matrix_svg(data, title)
        if data['genes']:
            if pdf: export_plot(data, output / 'gene_content.pdf', title)
            if png: export_plot(data, output / 'gene_content.png', title)
    (output / 'gene_content.svg').write_text(svg)
    (output / 'gene_content.html').write_text(report_html(data, svg, title))
    (output / 'gene_content.tsv').write_text(long_tsv(data))
    (output / 'gene_content.json').write_text(json.dumps(data, indent=2, ensure_ascii=False) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--symcap-table', type=Path)
    source.add_argument('--source', type=Path, help='Parent of saved MetaHopper sample folders')
    source.add_argument('--run', action='append', type=Path, help='Saved MetaHopper run; repeat for multiple samples')
    parser.add_argument('--rank', default='genus')
    parser.add_argument('--bins', help='Optional comma-separated genus bin stems; bypass automatic completeness selection')
    parser.add_argument('--min-completeness', type=float, default=20, help='Include a genus when at least one saved CheckM score exceeds this percent (default 20)')
    parser.add_argument('--bin-set', choices=['final', 'preliminary'], default='final')
    parser.add_argument('--panel', type=Path, help='Optional TSV/CSV with gene_name,gene_type,funct_category')
    parser.add_argument('--order', choices=['category', 'source'], default='category')
    parser.add_argument('--exclude-trna', action='store_true', help='Match the non-tRNA scope of the paper’s panels C/D')
    parser.add_argument('--exclude-uncharacterized', action='store_true', help='Hide source categories not_yet_classified, hypothetical and unknown')
    parser.add_argument('--title', help='Dashboard and figure title')
    parser.add_argument('-o', '--output', type=Path, required=True)
    parser.add_argument('--pdf', action='store_true', help='Also export PDF; requires matplotlib')
    parser.add_argument('--png', action='store_true', help='Also export PNG; requires matplotlib')
    parser.add_argument('--check-only', action='store_true', help='Validate saved analyses and write a sample/bin audit without generating a dashboard')
    parser.add_argument('--allow-incomplete', action='store_true', help='Explicitly export despite validation errors; the report is marked incomplete')
    args = parser.parse_args()
    try:
        if args.symcap_table:
            if args.check_only or args.allow_incomplete: raise ValueError('Analysis validation applies to saved runs, not curated-table imports')
            if args.panel:raise ValueError('--panel applies to saved-run comparisons, not curated-table imports')
            data = import_symcap(args.symcap_table)
        else:
            runs = args.run or sorted(p for p in args.source.iterdir() if p.is_dir() and (
                (p / 'run.json').is_file() or (p / ('final/bins' if args.bin_set == 'final' else 'bins')).is_dir()))
            runs = [p.resolve() for p in runs]
            from helper_script._internal.metahopper_gene_content_validation import inspect_runs, write_validation, summary
            inputs = inspect_runs(runs, args.rank, args.bin_set, args.bins.split(',') if args.bins else (), require_quality=not args.bins)
            audit = inputs['validation']
            write_validation(audit, args.output)
            print(summary(audit), flush=True)
            if not audit['passed'] and (not args.allow_incomplete or args.check_only):
                raise ValueError('Required analyses are missing, failed or stale. See ' + str(args.output / 'analysis_validation.tsv') +
                                 '. No dashboard was generated or refreshed. Complete the listed analyses, then repeat this command.')
            if args.check_only:
                print('Saved analysis audit: ' + str(args.output / 'analysis_validation.tsv'))
                return
            if args.rank != 'genus':
                if not args.bins: raise ValueError('Automatic completeness selection uses genus; specify --bins for another rank')
                data = from_runs(runs, args.rank, args.bins.split(','), args.bin_set, read_panel(args.panel))
                data['validation'] = audit
            else:
                data = build_cohort(runs, args.bins.split(',') if args.bins else (), args.min_completeness, args.bin_set, read_panel(args.panel), _inputs=inputs)
        if 'comparisons' in data:
            for item in data['comparisons']:
                item['data'] = order_columns(item['data'], args.order == 'category', args.exclude_trna, args.exclude_uncharacterized)
                item['hmm'] = order_columns(item['hmm'], args.order == 'category')
        else:
            data = order_columns(data, args.order == 'category', args.exclude_trna, args.exclude_uncharacterized)
        title = args.title or ('Symbiont gene content' if 'comparisons' in data else 'Gene-content comparison')
        write_outputs(data, args.output, title, args.pdf, args.png)
    except (OSError, ValueError, ImportError) as exc:
        parser.exit(1, f'ERROR: {exc}\n')
    count = f'{len(data["comparisons"])} genus comparisons' if 'comparisons' in data else f'{len(data["genomes"])} genomes/bins × {len(data["genes"])} genes'
    print(f'{count}: {args.output / "gene_content.html"}')


if __name__ == '__main__':
    main()
