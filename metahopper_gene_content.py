#!/usr/bin/env python3
"""Compare gene-content tables or saved MetaHopper bin annotations without rerunning analysis.

SymCap classifications are preserved as source calls. Annotation-only comparisons
use exact gene symbols and distinguish not detected from confirmed absence.
"""
from __future__ import annotations
import argparse
import colorsys
import csv
import hashlib
import html
import io
import json
from pathlib import Path

STATES = {'Functional': 'Source-classified functional', 'Putative': 'Uncertain / partial',
          'Pseudogene': 'Flagged pseudogene', 'Absent': 'Source-classified absent',
          'Detected': 'Detected annotation / copies', 'Not detected': 'Not detected in annotation',
          'Not assessed': 'Not assessed'}
NOTE = ('Annotation matches use exact gene symbols, not inferred orthology. Not detected is not evidence of gene loss. '
        'Functional and absent classifications imported from a curated table remain the source authors’ calls. '
        'Taxonomic bins can contain multiple genomes or strains.')


def esc(value):
    return html.escape(str(value), quote=True)


def color(category):
    hue = int(hashlib.sha256(category.encode()).hexdigest()[:8], 16) / 0xffffffff
    return '#%02x%02x%02x' % tuple(round(255 * v) for v in colorsys.hls_to_rgb(hue, .48, .55))


def fill(state, category):
    return {'Absent': '#ffffff', 'Not detected': '#edf2f7', 'Not assessed': '#cbd5e1',
            'Pseudogene': '#555555', 'Putative': '#d6b66b'}.get(state, color(category))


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


def from_runs(runs, rank='genus', bins=(), stage='final', panel=()):
    from metahopper_annotation_view import collect_features
    from metahopper_graph import fasta
    from metahopper_report import RunLayout, collect_annotation_rows
    if len({p.name for p in runs}) != len(runs):
        raise ValueError('Run folder names must be unique within a comparison')
    if any(not p or Path(p).name != p or p in ('.', '..') for p in [rank, *bins]):
        raise ValueError('Rank and bin names must be single filename components')
    genomes, observed, discovered = [], [], {}
    for run in runs:
        layout = RunLayout(run, stage)
        summaries = [r for r in collect_annotation_rows(layout) if r.get('rank') == rank]
        features = {b['bin']: b for b in collect_features(layout, summaries)['bins']}
        names = list(bins) or sorted(p.stem for p in (layout.base / 'bins' / rank).glob('*.fasta'))
        for name in names:
            path = layout.base / 'bins' / rank / (name + '.fasta')
            item = features.get(name)
            assessed = bool(item and not item['error'])
            gene_hits = {}
            if assessed:
                for row, detail in zip(item['features'], item['details']):
                    gene = row[1].strip()
                    if not gene:
                        continue
                    discovered.setdefault(gene, dict(id=gene, type=row[3], category='Unassigned'))
                    gene_hits.setdefault(gene, []).append((row, detail))
            meta = dict(id=run.name + '/' + name, sample=run.name, bin=name,
                        status='assessed' if assessed else 'not assessed', length_bp=None, gc_percent=None,
                        cds=None, contigs=None, source='saved Bakta annotation')
            if path.is_file():
                if not path.resolve().is_relative_to(layout.root.resolve()):
                    raise ValueError(f'Bin points outside its run: {name}')
                bp = gc = contigs = 0
                for _, seq in fasta(path):
                    bp += len(seq); gc += seq.count('G') + seq.count('C'); contigs += 1
                meta.update(length_bp=bp, gc_percent=100 * gc / bp if bp else None, contigs=contigs)
            if assessed:
                meta['cds'] = sum(row[3] == 'cds' for row in item['features'])
            genomes.append(meta)
            observed.append((assessed, gene_hits))
    genes = list(panel) or [discovered[k] for k in sorted(discovered)]
    if not genomes or not genes:
        raise ValueError('No comparable bins or named genes. Supply a panel or complete the saved bin annotations first.')
    matrix = []
    for assessed, hits in observed:
        cells = []
        for gene in genes:
            calls = hits.get(gene['id'], [])
            if not assessed:
                state, evidence = 'Not assessed', 'No current completed annotation for this bin'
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
            cells.append(dict(state=state, copies=len(calls) if calls else None, evidence=evidence))
        matrix.append(cells)
    return dict(schema='metahopper-gene-content-1', mode='annotation-symbols', genes=genes, genomes=genomes,
                matrix=matrix, note=NOTE)


def order_columns(data, by_category=True, exclude_trna=False, exclude_uncharacterized=False):
    indices = [i for i, g in enumerate(data['genes']) if (not exclude_trna or g['type'].lower() != 'trna')
               and (not exclude_uncharacterized or g['category'].lower() not in ('not_yet_classified', 'hypothetical', 'unknown'))]
    if by_category:
        indices.sort(key=lambda i: (data['genes'][i]['category'].lower(), i))
    return dict(data, genes=[data['genes'][i] for i in indices], matrix=[[row[i] for i in indices] for row in data['matrix']])


def matrix_svg(data, title='Gene-content comparison'):
    genes, genomes = data['genes'], data['genomes']
    cw, rh = 14, 22
    left = max(180, min(600, max(len(g['id']) for g in genomes) * 7 + 20))
    top = max(170, min(400, max(len(g['id']) for g in genes) * 7 + 60))
    width = max(1100, left + cw * len(genes) + 35)
    categories = list(dict.fromkeys(g['category'] for g in genes))
    category_labels, lx, ly = [], 15, top + rh * len(genomes) + 25
    for category in categories:
        item_width = len(category) * 6 + 35
        if lx + item_width > width - 15:
            lx, ly = 15, ly + 22
        category_labels.append((lx, ly, category));lx += item_width
    height = ly + 110
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-label="{esc(title)}">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="15" y="24" font-family="sans-serif" font-size="17">{esc(title)}</text>']
    for j, gene in enumerate(genes):
        x = left + j * cw
        parts.append(f'<rect x="{x}" y="{top-12}" width="{cw}" height="8" fill="{color(gene["category"])}"><title>{esc(gene["category"])}</title></rect>')
        parts.append(f'<text transform="translate({x+10},{top-18}) rotate(-90)" font-family="sans-serif" font-size="10">{esc(gene["id"])}</text>')
    for i, (genome, row) in enumerate(zip(genomes, data['matrix'])):
        y = top + i * rh
        parts.append(f'<text x="{left-8}" y="{y+15}" text-anchor="end" font-family="sans-serif" font-size="11">{esc(genome["id"])}</text>')
        for j, (gene, cell) in enumerate(zip(genes, row)):
            x = left + j * cw
            state = cell['state']
            tip = f'{genome["id"]} | {gene["id"]} | {STATES[state]} | {gene["category"]} | {cell["evidence"]}'
            opacity = '.65' if state == 'Detected' else '1'
            parts.append(f'<g><title>{esc(tip)}</title><rect x="{x+1}" y="{y+1}" width="{cw-2}" height="{rh-3}" fill="{fill(state,gene["category"])}" fill-opacity="{opacity}" stroke="#cbd5e1" stroke-width=".4"/>')
            if state in ('Putative', 'Not assessed'):
                parts.append(f'<path d="M{x+2},{y+rh-3} L{x+cw-2},{y+2}" stroke="#475569" stroke-width="1"/>')
            if state == 'Not detected' or (cell.get('copies') or 0) > 1:
                label = '?' if state == 'Not detected' else str(cell['copies'])
                parts.append(f'<text x="{x+cw/2}" y="{y+14}" text-anchor="middle" font-family="sans-serif" font-size="9">{label}</text>')
            parts.append('</g>')
    for x, y, category in category_labels:
        parts.append(f'<rect x="{x}" y="{y-10}" width="12" height="12" fill="{color(category)}"/><text x="{x+18}" y="{y}" font-family="sans-serif" font-size="10">{esc(category)}</text>')
    parts.append(f'<text x="15" y="{height-65}" font-family="sans-serif" font-size="11">Category-coloured = source-functional; translucent = annotation/copy detected; grey = pseudogene.</text>')
    parts.append(f'<text x="15" y="{height-45}" font-family="sans-serif" font-size="11">Diagonal = uncertain/unassessed; white = source-absent; ? = not detected. Not detected is not confirmed absence.</text>')
    parts.append(f'<text x="15" y="{height-25}" font-family="sans-serif" font-size="11">See the companion HTML/TSV for source calls and evidence.</text></svg>')
    return ''.join(parts)


def long_tsv(data):
    out = io.StringIO()
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(['genome', 'sample', 'bin', 'gene_name', 'gene_type', 'funct_category', 'status', 'copies', 'evidence'])
    for genome, row in zip(data['genomes'], data['matrix']):
        for gene, cell in zip(data['genes'], row):
            writer.writerow([genome['id'], genome.get('sample', ''), genome.get('bin', ''), gene['id'], gene['type'], gene['category'], cell['state'], cell['copies'], cell['evidence']])
    return out.getvalue()


def report_html(data, svg, title):
    categories = sorted({g['category'] for g in data['genes']})
    legend = ' '.join(f'<span><i style="background:{color(c)}"></i>{esc(c)}</span>' for c in categories)
    states = ' · '.join(esc(STATES[s]) for s in STATES if any(c['state'] == s for row in data['matrix'] for c in row))
    rows = []
    headers = ''.join(f'<th data-gene="{j}"><span>{esc(g["id"])}</span></th>' for j, g in enumerate(data['genes']))
    for i, (genome, cells) in enumerate(zip(data['genomes'], data['matrix'])):
        tds = []
        for j, (gene, cell) in enumerate(zip(data['genes'], cells)):
            tip = f'{genome["id"]} | {gene["id"]} | {STATES[cell["state"]]} | {cell["evidence"]}'
            mark = '?' if cell['state'] == 'Not detected' else str(cell['copies']) if (cell['copies'] or 0) > 1 else '╱' if cell['state'] in ('Putative', 'Not assessed') else ''
            tds.append(f'<td data-gene="{j}" title="{esc(tip)}" style="background:{fill(cell["state"],gene["category"])};opacity:{.65 if cell["state"]=="Detected" else 1}">{mark}</td>')
        rows.append(f'<tr data-genome="{i}"><th>{esc(genome["id"])}</th>'+''.join(tds)+'</tr>')
    payload = json.dumps(data, separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')
    return ('<!doctype html><meta charset="utf-8"><title>'+esc(title)+'</title><style>'
            'body{font:14px system-ui;color:#1e293b;margin:24px;background:#f8fafc}h1{font-size:22px}button,input,select{font:inherit;margin:5px;padding:7px}.legend{display:flex;gap:14px;flex-wrap:wrap;margin:12px 0}.legend i{display:inline-block;width:12px;height:12px;margin-right:5px}.scroll{overflow:auto;max-height:76vh;background:white}table{border-collapse:separate;border-spacing:1px}td{min-width:12px;height:20px;text-align:center;font-size:9px}th{font-weight:400;white-space:nowrap}thead th{height:160px;vertical-align:bottom;position:sticky;top:0;background:white;z-index:2}thead span{writing-mode:vertical-rl;transform:rotate(180deg);padding:4px}tbody th{position:sticky;left:0;background:white;padding:4px 10px;text-align:right;z-index:1}p{max-width:1100px;line-height:1.5}</style>'
            '<h1>'+esc(title)+'</h1><p>'+esc(data['note'])+'</p>'
            '<label>Search genes <input id="genes" type="search"></label><label>Search genomes/bins <input id="genomes" type="search"></label>'
            '<label>Category <select id="category"><option value="">All</option>'+''.join('<option>'+esc(c)+'</option>' for c in categories)+'</select></label>'
            '<button id="reset">Reset</button><a href="gene_content.svg" download>Download full SVG</a> · <a href="gene_content.tsv" download>Download evidence TSV</a>'
            '<div class="legend">'+legend+'</div><p>'+states+'</p><p id="count"></p><div class="scroll"><table><thead><tr><th>Genome / bin</th>'+headers+'</tr></thead><tbody>'+''.join(rows)+'</tbody></table></div>'
            '<script type="application/json" id="data">'+payload+'</script><script>'
            'const D=JSON.parse(document.getElementById("data").textContent),E=id=>document.getElementById(id);'
            'function filter(){let visible=new Set(D.genes.map((g,i)=>({g,i})).filter(({g})=>(!E("category").value||g.category===E("category").value)&&g.id.toLowerCase().includes(E("genes").value.toLowerCase())).map(x=>x.i));let n=0;document.querySelectorAll("[data-gene]").forEach(e=>e.hidden=!visible.has(Number(e.dataset.gene)));document.querySelectorAll("[data-genome]").forEach(e=>{e.hidden=!D.genomes[Number(e.dataset.genome)].id.toLowerCase().includes(E("genomes").value.toLowerCase());if(!e.hidden)n++;});E("count").textContent=n+" genomes/bins × "+visible.size+" genes; hover over cells for evidence.";}'
            '["genes","genomes","category"].forEach(id=>E(id).addEventListener("input",filter));E("reset").onclick=()=>{["genes","genomes","category"].forEach(id=>E(id).value="");filter();};filter();</script>')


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
                                   alpha=.65 if state == 'Detected' else 1))
    ax.set(xlim=(0, len(genes)), ylim=(len(genomes), -1.5))
    ax.set_xticks([i + .45 for i in range(len(genes))], [g['id'] for g in genes], rotation=90, fontsize=5)
    ax.set_yticks([i + .45 for i in range(len(genomes))], [g['id'] for g in genomes], fontsize=6)
    ax.xaxis.tick_top();ax.tick_params(length=0)
    for spine in ax.spines.values():spine.set_visible(False)
    cats = list(dict.fromkeys(g['category'] for g in genes))
    ax.legend(handles=[Patch(facecolor=color(c), label=c) for c in cats], loc='upper left', bbox_to_anchor=(0, -.02), ncol=4, fontsize=6)
    fig.suptitle(title, fontsize=11)
    fig.text(.02, .01, 'Not detected ≠ confirmed absent. Colours: functional category; grey: pseudogene; hatch: uncertain/unassessed; pale grey: not detected.', fontsize=6)
    fig.savefig(path, bbox_inches='tight', dpi=180)
    plt.close(fig)


def write_outputs(data, output, title='Gene-content comparison', pdf=False, png=False):
    if not data['genes'] or not data['genomes']:
        raise ValueError('Comparison has no genes or genomes')
    output.mkdir(parents=True, exist_ok=True)
    svg = matrix_svg(data, title)
    (output / 'gene_content.svg').write_text(svg)
    (output / 'gene_content.html').write_text(report_html(data, svg, title))
    (output / 'gene_content.tsv').write_text(long_tsv(data))
    (output / 'gene_content.json').write_text(json.dumps(data, indent=2, ensure_ascii=False) + '\n')
    if pdf:export_plot(data, output / 'gene_content.pdf', title)
    if png:export_plot(data, output / 'gene_content.png', title)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--symcap-table', type=Path)
    source.add_argument('--source', type=Path, help='Parent of saved MetaHopper sample folders')
    source.add_argument('--run', action='append', type=Path, help='Saved MetaHopper run; repeat for multiple samples')
    parser.add_argument('--rank', default='genus')
    parser.add_argument('--bins', help='Comma-separated bin filename stems; keep biological comparisons within a lineage')
    parser.add_argument('--bin-set', choices=['final', 'preliminary'], default='final')
    parser.add_argument('--panel', type=Path, help='Optional TSV/CSV with gene_name,gene_type,funct_category')
    parser.add_argument('--order', choices=['category', 'source'], default='category')
    parser.add_argument('--exclude-trna', action='store_true', help='Match the non-tRNA scope of the paper’s panels C/D')
    parser.add_argument('--exclude-uncharacterized', action='store_true', help='Hide source categories not_yet_classified, hypothetical and unknown')
    parser.add_argument('--title', default='Gene-content comparison')
    parser.add_argument('-o', '--output', type=Path, required=True)
    parser.add_argument('--pdf', action='store_true', help='Also export PDF; requires matplotlib')
    parser.add_argument('--png', action='store_true', help='Also export PNG; requires matplotlib')
    args = parser.parse_args()
    try:
        if args.symcap_table:
            if args.panel:raise ValueError('--panel applies to saved-run comparisons, not curated-table imports')
            data = import_symcap(args.symcap_table)
        else:
            runs = args.run or sorted(p for p in args.source.iterdir() if p.is_dir() and (p / ('final/bins' if args.bin_set == 'final' else 'bins')).is_dir())
            data = from_runs([p.resolve() for p in runs], args.rank, args.bins.split(',') if args.bins else (), args.bin_set, read_panel(args.panel))
        data = order_columns(data, args.order == 'category', args.exclude_trna, args.exclude_uncharacterized)
        write_outputs(data, args.output, args.title, args.pdf, args.png)
    except (OSError, ValueError, ImportError) as exc:
        parser.exit(1, f'ERROR: {exc}\n')
    print(f'{len(data["genomes"])} genomes/bins × {len(data["genes"])} genes: {args.output / "gene_content.html"}')


if __name__ == '__main__':
    main()
