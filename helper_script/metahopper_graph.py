#!/usr/bin/env python3
"""Build a sequence-free GFA1 graph catalogue for MetaHopper reports.

Contig-to-segment links use recorded assembler identifiers, matching names in a
known source graph, or unique exact sequence matches (either strand). Numeric
contig suffixes and taxonomic co-membership are never used to invent links.
"""
from __future__ import annotations

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import argparse
import csv
import gzip
import hashlib
import json
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

SCHEMA = 'metahopper-graphs-1'
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
MEGAHIT_GRAPH_SCHEMA = 2


def opn(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def fasta(path):
    with opn(path) as f:
        name, parts = None, []
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts).upper()
                name, parts = line[1:].split()[0], []
            elif name is not None:
                parts.append(line.strip())
        if name is not None:
            yield name, ''.join(parts).upper()


def table(path):
    if not Path(path).is_file():
        return []
    with open(path, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def export_megahit_graph(root, intermediate_dir=None, force=False, max_links=10000000):
    """Save a GFA of same-k exact contig-end overlaps, keeping MEGAHIT IDs.

    This follows MEGAHIT's contig2fastg endpoint-matching algorithm, rather
    than claiming to recover its internal succinct de Bruijn graph. Fresh
    runs include final-round intermediate unitigs and earlier finalized
    contigs. Old runs can use their retained final contigs; absent unitigs
    and connections through them cannot be restored. Different k values
    are separate graphs within the GFA, with no invented cross-k links.
    """
    root = Path(root).resolve()
    source = root / 'megahit/final.contigs.fa'
    if not source.is_file():
        raise ValueError(f'No retained MEGAHIT contigs: {source}')
    if max_links < 1:
        raise ValueError('MEGAHIT graph link limit must be positive')
    dest = source.parent / 'assembly.gfa'
    manifest = source.parent / 'assembly_graph.json'

    def stamp(path):
        stat = Path(path).stat()
        return dict(size=stat.st_size, mtime_ns=stat.st_mtime_ns)

    source_stamp = stamp(source)
    try:
        previous = json.loads(manifest.read_text())
    except (OSError, ValueError):
        previous = {}
    if dest.exists() and previous.get('export_schema') not in (1, MEGAHIT_GRAPH_SCHEMA) and not force:
        raise ValueError(f'{dest} already exists without an exporter record; preserve it or explicitly force export')
    if (not force and previous.get('export_schema') == MEGAHIT_GRAPH_SCHEMA
            and previous.get('status') == 'completed' and previous.get('input') == source_stamp
            and dest.is_file() and previous.get('output') == stamp(dest)):
        return dict(previous, cached=True)

    directory = Path(intermediate_dir) if intermediate_dir else root / 'work/megahit/intermediate_contigs'
    candidates = []
    for path in directory.glob('k*.contigs.fa'):
        match = re.fullmatch(r'k(\d+)\.contigs\.fa', path.name)
        if match and path.stat().st_size:
            candidates.append((int(match[1]), path))
    parts = [max(candidates, key=lambda x: x[0])[1]] if candidates else []
    parts += sorted(p for p in directory.glob('k*.final.contigs.fa') if p.stat().st_size)
    parts = list(dict.fromkeys(parts))
    scope = 'intermediates' if parts else 'retained_contigs'
    nodes = {}
    renamed_intermediates = 0
    # Retained contig names are authoritative. Intermediate outputs from separate
    # writers can reuse a numeric identifier for another sequence; namespace these
    # neighbours instead of losing the entire graph or changing a retained ID.
    for path in [source] + parts:
        seen = set()
        for name, seq in fasta(path):
            match = re.fullmatch(r'k(\d+)_\d+', name)
            if not match or int(match[1]) < 1 or int(match[1]) % 2 != 1:
                raise ValueError(f'Cannot infer a valid MEGAHIT k value from contig ID {name!r} in {path}')
            if name in seen:
                raise ValueError(f'Duplicate contig ID {name!r} in {path}')
            seen.add(name)
            if not seq or not re.fullmatch(r'[ACGTRYSWKMBDHVN]+', seq):
                raise ValueError(f'Invalid DNA sequence for {name!r} in {path}')
            record = (seq, int(match[1]))
            if name in nodes and nodes[name] != record:
                renamed_intermediates += 1
                name = 'intermediate_' + hashlib.sha256(path.name.encode()).hexdigest()[:12] + '_' + name
            nodes[name] = record
    if not nodes:
        raise ValueError('No MEGAHIT contigs available for graph export')

    def reverse(seq):
        return seq.translate(COMPLEMENT)[::-1]

    starts = defaultdict(list)
    for name, (seq, k) in nodes.items():
        if len(seq) <= k:
            continue
        for end, orient in ((seq[:k], '+'), (reverse(seq[-k:]), '-')):
            if re.fullmatch(r'[ACGT]+', end):
                starts[(k, end)].append((name, orient))
    flip = {'+': '-', '-': '+'}
    links = 0
    # Never expose a partial graph or overwrite a valid graph on export failure.
    with tempfile.TemporaryDirectory(prefix='.megahit_graph_', dir=dest.parent) as temporary:
        partial = Path(temporary) / dest.name
        with partial.open('w') as handle:
            handle.write(f'H\tVN:Z:1.0\tTS:Z:megahit_kmer_overlaps\tSC:Z:{scope}\n')
            for name, (seq, k) in nodes.items():
                handle.write(f'S\t{name}\t{seq}\tLN:i:{len(seq)}\tKK:i:{k}\n')
            for name, (seq, k) in nodes.items():
                if len(seq) <= k:
                    continue
                for end, orient in ((seq[-k:], '+'), (reverse(seq[:k]), '-')):
                    for target, target_orient in starts.get((k, end), ()):
                        edge = (name, orient, target, target_orient)
                        opposite = (target, flip[target_orient], name, flip[orient])
                        if edge > opposite:
                            continue
                        links += 1
                        if links > max_links:
                            raise ValueError(f'MEGAHIT overlap graph exceeds {max_links:,} links; no partial graph saved')
                        handle.write(f'L\t{name}\t{orient}\t{target}\t{target_orient}\t{k}M\n')
        result = dict(export_schema=MEGAHIT_GRAPH_SCHEMA, status='completed', input=source_stamp,
                      output=stamp(partial), construction='megahit_kmer_overlaps', source_scope=scope,
                      source_files=[str(p.relative_to(root)) if p.is_relative_to(root) else str(p) for p in parts + [source]],
                      segments=len(nodes), links=links, renamed_intermediates=renamed_intermediates,
                      kmer_sizes=sorted({k for _, k in nodes.values()}))
        record = Path(temporary) / manifest.name
        record.write_text(json.dumps(result, indent=2) + '\n')
        partial.replace(dest)
        record.replace(manifest)
    return dict(result, cached=False)


def sequence_key(seq):
    return (len(seq), hashlib.sha256(seq.encode('ascii')).hexdigest())


def path_steps(text):
    # GFA1.2 semicolons mark jumps; a path still identifies these segments.
    parts = re.split(r'(?<=[+-])[,;]', text)
    if not parts or any(len(x) < 2 or x[-1] not in '+-' for x in parts):
        raise ValueError('Malformed GFA path segment list')
    return [[x[:-1], x[-1]] for x in parts]


def load_gfa(path, graph_id, max_nodes=200000, sequence_queries=None):
    source_before = Path(path).stat()
    nodes, links, paths, seq_index = {}, [], {}, defaultdict(list)
    metadata = {}
    unsupported = Counter()
    with opn(path) as f:
        for number, line in enumerate(f, 1):
            p = line.rstrip('\r\n').split('\t')
            kind = p[0]
            if not kind or kind.startswith('#'):
                continue
            try:
                if kind == 'H':
                    if any(x.startswith('VN:Z:2') for x in p[1:]):
                        raise ValueError('GFA2 is unsupported; provide GFA1')
                    tags = {x[:2]: x[5:] for x in p[1:] if len(x) >= 5 and x[2:5] == ':Z:'}
                    if tags.get('TS') == 'megahit_kmer_overlaps':
                        metadata.update(construction=tags['TS'], source_scope=tags.get('SC', 'unknown'))
                elif kind == 'S':
                    if len(p) < 3 or p[1] in nodes:
                        raise ValueError('Missing or duplicate segment identifier')
                    if p[2].isdigit() and len(p) >= 4:
                        raise ValueError('GFA2 segment record; provide GFA1')
                    if len(nodes) >= max_nodes:
                        raise ValueError(f'Graph exceeds {max_nodes:,} segments')
                    seq = p[2].upper()
                    tags = {x[:2]: x[5:] for x in p[3:] if len(x) >= 5 and x[2] == ':' and x[4] == ':'}
                    length = len(seq) if seq != '*' else int(tags.get('LN', 0))
                    if length < 0:
                        raise ValueError('Negative segment length')
                    depth = None
                    for tag in ('dp', 'DP'):
                        if tag in tags:
                            try:
                                value = float(tags[tag])
                                depth = value
                                if not (0 <= depth < float('inf')):
                                    depth = None
                                break
                            except ValueError:
                                pass
                    nodes[p[1]] = dict(id=p[1], length=length, depth=depth, sequence_present=seq != '*')
                    for tag, field in [('KC', 'kmer_count'), ('RC', 'read_count')]:
                        try:
                            if tag in tags:
                                count = int(tags[tag])
                                if count >= 0:
                                    nodes[p[1]][field] = count
                        except ValueError:
                            pass
                    if seq != '*':
                        forward = sequence_key(seq)
                        reverse = sequence_key(seq.translate(COMPLEMENT)[::-1])
                        if sequence_queries is None or forward in sequence_queries:
                            seq_index[forward].append([p[1], '+'])
                        if sequence_queries is None or reverse in sequence_queries:
                            seq_index[reverse].append([p[1], '-'])
                elif kind in ('L', 'J'):
                    if len(p) < 6 or p[2] not in ('+', '-') or p[4] not in ('+', '-'):
                        raise ValueError('Malformed link/jump record')
                    links.append(dict(source=p[1], source_orient=p[2], target=p[3], target_orient=p[4],
                                      overlap=p[5], kind=kind))
                elif kind == 'P':
                    if len(p) < 4 or p[1] in paths:
                        raise ValueError('Malformed or duplicate path')
                    paths[p[1]] = path_steps(p[2])
                elif kind == 'W':
                    if len(p) < 7:
                        raise ValueError('Malformed walk')
                    steps = [[m[1], '+' if m[0] == '>' else '-'] for m in re.findall(r'([><])([^><]+)', p[6])]
                    if not steps or ''.join(('>' if s[1] == '+' else '<') + s[0] for s in steps) != p[6]:
                        raise ValueError('Malformed walk steps')
                    # SeqId alone is ambiguous across samples, haplotypes or intervals.
                    key = '#'.join(p[1:6])
                    if key in paths:
                        raise ValueError('Duplicate walk identifier')
                    paths[key] = steps
                else:
                    unsupported[kind] += 1
            except (ValueError, IndexError) as e:
                raise ValueError(f'{path.name}:{number}: {e}') from e
    if not nodes:
        raise ValueError('No GFA1 segments found')
    missing = sum(x['source'] not in nodes or x['target'] not in nodes for x in links)
    if missing:
        raise ValueError(f'{missing} links reference absent segments')
    for name, steps in paths.items():
        if any(s[0] not in nodes for s in steps):
            raise ValueError(f'Path {name} references absent segments')
    # Opposite-strand representations of the same physical link are duplicates.
    seen, unique = set(), []
    flip = {'+': '-', '-': '+'}
    for edge in links:
        a = (edge['source'], edge['source_orient'], edge['target'], edge['target_orient'])
        b = (edge['target'], flip[edge['target_orient']], edge['source'], flip[edge['source_orient']])
        key = (min(a, b), edge['kind'], edge['overlap'])
        if key not in seen:
            seen.add(key)
            unique.append(edge)
    graph = dict(id=graph_id, source=graph_id, nodes=list(nodes.values()), links=unique,
                 ignored_record_types=dict(unsupported), **metadata)
    from helper_script._internal.metahopper_run_info import file_sha256
    graph['source_sha256'] = file_sha256(path)
    source_after = Path(path).stat()
    if (source_before.st_size, source_before.st_mtime_ns) != (source_after.st_size, source_after.st_mtime_ns):
        raise ValueError('Source graph changed while reading; regenerate after assembly finishes')
    return graph, nodes, paths, seq_index


def match_sequence(seq, seq_index):
    hits = seq_index.get(sequence_key(seq), [])
    distinct = {h[0] for h in hits}
    if len(distinct) != 1:
        return None, ('ambiguous_exact_sequence' if distinct else 'no_exact_segment_match')
    return [hits[0]], 'unique_exact_sequence'


def compact_catalog(result, min_nodes=200000, hops=2):
    """Keep complete UI-supported neighbourhoods while preserving each source GFA.

    The catalogue only maps known report contigs. Nodes farther than the UI's
    maximum two-link neighbourhood from *every* mapped contig cannot be shown
    by that UI. Excluding them from the display catalogue changes no requested
    neighbourhood and does not alter or delete the source GFA.
    """
    if hops < 2:
        raise ValueError('The report supports two-link neighbourhoods; retain at least two hops')
    seeds = defaultdict(set)
    for mappings in result.get('contigs', {}).values():
        for mapping in mappings:
            seeds[mapping['graph']].update(step[0] for step in mapping['steps'])
    retained = []
    for graph in result['graphs']:
        if len(graph['nodes']) <= min_nodes:
            retained.append(graph)
            continue
        source_nodes, source_links = len(graph['nodes']), len(graph['links'])
        chosen = set(seeds[graph['id']])
        if not chosen:
            result['warnings'].append(graph['id'] + ': no report contigs map to this source; its full GFA remains available')
            continue
        frontier = set(chosen)
        for _ in range(hops):
            following = set()
            # A small number of scans avoids allocating a second full adjacency
            # index for multi-million-segment source graphs.
            for edge in graph['links']:
                if edge['source'] in frontier:
                    following.add(edge['target'])
                if edge['target'] in frontier:
                    following.add(edge['source'])
            following.difference_update(chosen)
            chosen.update(following)
            frontier = following
            if not frontier:
                break
        graph['nodes'] = [node for node in graph['nodes'] if node['id'] in chosen]
        graph['links'] = [edge for edge in graph['links'] if edge['source'] in chosen and edge['target'] in chosen]
        graph['catalogue_scope'] = dict(kind='mapped_contig_neighbourhoods', hops=hops,
                                       source_nodes=source_nodes, source_links=source_links,
                                       retained_nodes=len(graph['nodes']), retained_links=len(graph['links']))
        retained.append(graph)
        result['warnings'].append(graph['id'] + f': display catalogue retains complete {hops}-link neighbourhoods of all mapped contigs '
                                  f'({len(graph["nodes"]):,} of {source_nodes:,} source segments). Full source GFA is preserved.')
    result['graphs'] = retained
    return result


def build_catalog(root, stage='final', contig_ids=None, graph_paths=(), max_nodes=4000000):
    root = Path(root).resolve()
    if not root.is_dir() or stage not in ('final', 'preliminary'):
        raise ValueError('Graph input must be an existing run directory with a final or preliminary bin set')
    base = root / 'final' if stage == 'final' else root
    result = dict(schema=SCHEMA, stage=stage, run_name=root.name, graphs=[], contigs={}, unmapped={}, warnings=[])
    # Completed older runs may have retained MEGAHIT intermediates after export
    # failed. Report regeneration retries only graph export, never read assembly.
    if (root / 'megahit/final.contigs.fa').is_file() and not (root / 'megahit/assembly.gfa').is_file():
        try:
            export_megahit_graph(root)
        except (OSError, ValueError) as exc:
            result['warnings'].append('MEGAHIT graph export failed: ' + str(exc))
    wanted = set(contig_ids) if contig_ids is not None else None
    prov = table(root / 'final/assembly/contig_provenance.tsv') if stage == 'final' else []
    by_source = defaultdict(list)
    if prov:
        for row in prov:
            cid = row.get('final_contig')
            if not cid or (wanted is not None and cid not in wanted):
                continue
            by_source[(row.get('source_type'), row.get('source_rank'), row.get('source_bin'))].append(row)
    else:
        source = next((p for p in [base / 'assembly/consolidated_contigs.fasta', root / 'assembly/preliminary_contigs.fasta',
                                   root / 'megahit/final.contigs.fa'] if p.is_file()), None)
        if source:
            for cid, _ in fasta(source):
                if wanted is None or cid in wanted:
                    by_source[('original', '', '')].append(dict(final_contig=cid, source_record=cid))
    if wanted is None:
        wanted = {row['final_contig'] for rows in by_source.values() for row in rows}
    # Only report-sequence matches are queried. Retain every matching source
    # segment for those hashes (including duplicates and both orientations),
    # without building millions of unneeded sequence-index entries.
    reference = next((p for p in (base / 'assembly/consolidated_contigs.fasta',
                     base / 'assembly/preliminary_contigs.fasta', root / 'megahit/final.contigs.fa') if p.is_file()), None)
    sequence_queries = {sequence_key(seq) for cid, seq in fasta(reference) if cid in wanted} if reference else None
    if not sequence_queries:
        sequence_queries = None
    result['lengths'] = {r['contig']: int(r['length_bp']) for r in table(base / 'classification/contig_classification.tsv')
                         if r.get('contig') in wanted and str(r.get('length_bp', '')).isdigit()}
    loaded = {}

    def get_graph(path):
        path = Path(path).resolve()
        if path in loaded:
            return loaded[path]
        try:
            graph_id = path.relative_to(root).as_posix()
        except ValueError:
            graph_id = 'external/' + hashlib.sha256(str(path).encode()).hexdigest()[:12] + '/' + path.name
        try:
            data = load_gfa(path, graph_id, max_nodes, sequence_queries=sequence_queries)
        except (ValueError, OSError) as e:
            result['warnings'].append(f'{graph_id}: {e}')
            loaded[path] = None
            return None
        loaded[path] = data
        result['graphs'].append(data[0])
        if data[0].get('construction') == 'megahit_kmer_overlaps':
            message = graph_id + ': MEGAHIT links represent exact contig-end overlaps within each k value.'
            if data[0].get('source_scope') == 'retained_contigs':
                message += ' Rebuilt from retained contigs only; missing intermediate segments and their links are not recoverable.'
            result['warnings'].append(message)
        if data[0]['ignored_record_types']:
            result['warnings'].append(graph_id + ': unsupported records omitted: ' +
                                      ', '.join(f'{k}={v}' for k, v in data[0]['ignored_record_types'].items()))
        return data

    preliminary_graphs = list(map(Path, graph_paths))
    for folder in (root / 'assembly', root / 'megahit'):
        if folder.is_dir():
            preliminary_graphs.extend(sorted(folder.glob('*.gfa')))
            preliminary_graphs.extend(sorted(folder.glob('*.gfa.gz')))
    preliminary_graphs = list(dict.fromkeys(p.resolve() for p in preliminary_graphs))

    original_ids = {r.get('source_record') for (kind, _, _), rows in by_source.items() if kind == 'original' for r in rows}
    original_sequences = {}
    if preliminary_graphs and original_ids:
        source = next((p for p in (root / 'assembly/preliminary_contigs.fasta', root / 'megahit/final.contigs.fa') if p.is_file()), None)
        if source:
            original_sequences = {c: s for c, s in fasta(source) if c in original_ids}
        elif (root / 'final/assembly/consolidated_contigs.fasta').is_file():
            final_to_original = {r['final_contig']: r.get('source_record') for (kind, _, _), rows in by_source.items()
                                 if kind == 'original' for r in rows}
            original_sequences = {final_to_original[c]: s for c, s in fasta(root / 'final/assembly/consolidated_contigs.fasta')
                                  if c in final_to_original}

    def matching(data, name, seq=None, alias=None):
        graph, nodes, paths, seq_index = data
        key = alias or name
        if key in paths:
            return paths[key], 'recorded_path' if alias else 'source_path_name'
        if key in nodes:
            # Known-source names may be trusted, but reject a detectable content mismatch.
            if seq is not None:
                hits = seq_index.get(sequence_key(seq), [])
                if any(h[0] == key for h in hits):
                    return [next(h for h in hits if h[0] == key)], 'recorded_segment' if alias else 'source_segment_name'
                if nodes[key]['length'] and nodes[key]['length'] != len(seq):
                    return None, 'source_name_length_mismatch'
                # Equal length is not sufficient proof when sequence is available.
                if nodes[key]['sequence_present']:
                    return None, 'source_name_sequence_mismatch'
            return [[key, '+']], 'recorded_segment' if alias else 'source_segment_name'
        if seq is not None:
            return match_sequence(seq, seq_index)
        return None, 'no_recorded_graph_identifier'

    for (kind, rank, bin_name), rows in by_source.items():
        if kind == 'reassembled':
            # Never associate original fallbacks with graphs of rejected candidates.
            directory = root / 'reassembly' / str(rank) / str(bin_name)
            gpath = next((p for p in [directory / 'assembly.gfa', directory / 'assembly.gfa.gz'] if p.is_file()), None)
            data = get_graph(gpath) if gpath else None
            seqs = dict(fasta(directory / 'assembly.fasta')) if data and (directory / 'assembly.fasta').is_file() else {}
            aliases = {r['contig']: r['gfa_record'] for r in table(directory / 'contig_graph_aliases.tsv')
                       if r.get('contig') and r.get('gfa_record')}
            for row in rows:
                cid, original = row['final_contig'], row.get('source_record', '')
                if not data:
                    result['unmapped'][cid] = 'source_graph_unavailable'
                    continue
                # Old pipeline records were renamed; only a preserved alias or exact
                # sequence can recover numeric Unicycler identifiers safely.
                steps, method = matching(data, original, seqs.get(original), aliases.get(original))
                if steps:
                    result['contigs'][cid] = [dict(graph=data[0]['id'], steps=steps, method=method)]
                else:
                    result['unmapped'][cid] = method
        else:
            datas = [d for p in preliminary_graphs if (d := get_graph(p)) is not None]
            for row in rows:
                cid, original = row['final_contig'], row.get('source_record', '')
                matches = []
                for data in datas:
                    steps, method = matching(data, original, original_sequences.get(original))
                    if steps:
                        matches.append(dict(graph=data[0]['id'], steps=steps, method=method))
                if len(matches) == 1:
                    result['contigs'][cid] = matches
                else:
                    result['unmapped'][cid] = 'multiple_source_graph_matches' if matches else 'preliminary_graph_unavailable_or_unmatched'
    for cid in wanted:
        if cid not in result['contigs'] and cid not in result['unmapped']:
            result['unmapped'][cid] = 'provenance_unavailable'
    # A contig's mapped read depth is a segment measurement only when it maps
    # to one equally long segment. Never spread whole-path depth over its nodes.
    coverage = {}
    for row in table(base / 'classification/contig_classification.tsv'):
        try:
            value = float(row.get('mean_depth', row.get('coverage', '')))
            if 0 <= value < float('inf'):
                coverage[row['contig']] = value
        except (ValueError, TypeError, KeyError):
            pass
    by_graph = {data[0]['id']: data[1] for data in loaded.values() if data is not None}
    depths = defaultdict(list)
    for cid, mappings in result['contigs'].items():
        for mapping in mappings:
            if cid not in coverage or len(mapping['steps']) != 1:
                continue
            node = by_graph[mapping['graph']][mapping['steps'][0][0]]
            if result['lengths'].get(cid) == node['length']:
                depths[(mapping['graph'], node['id'])].append(coverage[cid])
    for (gid, sid), values in depths.items():
        node = by_graph[gid][sid]
        # Conflicting mappings are not a segment-level coverage estimate.
        if node.get('depth') is None and len(set(values)) == 1:
            node['depth'] = values[0]
            node['depth_source'] = 'mapped_contig'
    compact_catalog(result)
    result['counts'] = dict(graphs=len(result['graphs']), matched_contigs=len(result['contigs']),
                            unmatched_contigs=len(result['unmapped']))
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-i', '--input', type=Path, required=True)
    p.add_argument('-o', '--output', type=Path)
    p.add_argument('--bin-set', choices=['auto', 'preliminary', 'final'], default='auto')
    p.add_argument('--graph', type=Path, action='append', default=[], help='Additional GFA1 for preliminary contigs')
    p.add_argument('--max-nodes', type=int, default=4000000,
                   help='Maximum segments per input GFA; large display catalogues retain complete two-link neighbourhoods')
    p.add_argument('--export-megahit-graph', action='store_true',
                   help='Export megahit/assembly.gfa before building the catalogue; old runs use retained contigs')
    p.add_argument('--force-megahit-graph', action='store_true', help='Rebuild the MEGAHIT GFA even when cached')
    p.add_argument('--megahit-max-links', type=int, default=10000000, help='Maximum exported MEGAHIT overlap links')
    a = p.parse_args()
    if a.max_nodes < 1:
        p.error('--max-nodes must be positive')
    if a.megahit_max_links < 1:
        p.error('--megahit-max-links must be positive')
    if a.force_megahit_graph and not a.export_megahit_graph:
        p.error('--force-megahit-graph requires --export-megahit-graph')
    if a.export_megahit_graph:
        try:
            exported = export_megahit_graph(a.input, force=a.force_megahit_graph, max_links=a.megahit_max_links)
        except (OSError, ValueError) as exc:
            p.exit(1, f'ERROR: {exc}\n')
        print(f'MEGAHIT GFA: {a.input / "megahit/assembly.gfa"}; '
              f'{exported["segments"]:,} segments, {exported["links"]:,} links; '
              f'source scope: {exported["source_scope"]}; cached: {exported["cached"]}')
    stage = 'final' if a.bin_set == 'auto' and (a.input / 'final/bins').is_dir() else a.bin_set
    if stage == 'auto':
        stage = 'preliminary'
    data = build_catalog(a.input, stage, graph_paths=a.graph, max_nodes=a.max_nodes)
    dest = a.output or a.input / f'assembly_graphs.{stage}.json'
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(data, separators=(',', ':'), allow_nan=False))
    print(f'Graph catalogue: {dest}; {data["counts"]}')
    for graph in data['graphs']:
        scope = graph.get('catalogue_scope')
        if scope:
            print(f'Display graph: {graph["id"]}; {scope["retained_nodes"]:,} / {scope["source_nodes"]:,} segments; '
                  f'{scope["retained_links"]:,} / {scope["source_links"]:,} links; {scope["hops"]}-link neighbourhoods')
    for warning in data['warnings']:
        print('WARNING:', warning)


VIEWER_HTML = r'''
<dialog id="graph-dialog" class="graph-dialog" aria-labelledby="graph-heading">
  <div class="row" style="justify-content:space-between;align-items:center">
    <h2 id="graph-heading" style="margin:0">Assembly graph for selected contigs</h2>
    <button id="graph-close" type="button">Close</button>
  </div>
  <div class="row">
    <div><label for="graph-component">Explore component</label><select id="graph-component"><option value="all">All selected components</option></select></div>
    <div><label for="graph-hops">Neighbourhood</label><select id="graph-hops"><option value="0">Selected segments only</option><option value="1" selected>One link away</option><option value="2">Two links away</option></select></div>
    <div><label for="graph-limit">Node limit</label><select id="graph-limit"><option value="200">200</option><option value="500" selected>500</option><option value="1000">1000</option></select></div>
    <div><label for="graph-labels">Segment labels</label><select id="graph-labels"><option value="yes">Show labels</option><option value="no">Hide labels</option></select></div>
    <button id="graph-fit" type="button">Fit graph</button>
    <button id="graph-download" type="button" disabled>Download SVG</button>
  </div>
  <div class="row" style="margin-top:10px">
    <button id="graph-select-all" type="button">Select all nodes</button>
    <button id="graph-select-none" type="button">Clear node selection</button>
    <button id="graph-export-tsv" type="button" disabled>Export selected nodes (TSV)</button>
    <button id="graph-export-fasta" type="button" disabled>Export selected nodes (FASTA)</button>
    <span id="graph-selection-count" role="status">0 nodes selected</span>
  </div>
  <p class="note">Hover for length and coverage; click to select for export; drag to move. Length scales with bp; thickness with coverage. Connector width uses endpoint coverage, not link support.</p>
  <p id="graph-status" class="note" role="status"></p>
  <p id="graph-component-status" class="note" role="status"></p>
  <p id="graph-sources" class="note"></p>
  <div id="graph-stage" class="graph-stage"></div>
  <div id="graph-tooltip" class="tip graph-tooltip" role="tooltip"></div>
  <p id="graph-export-status" class="note" role="status"></p>
  <details><summary>Local source graph for FASTA export (offline or large graphs)</summary>
    <label for="graph-sequence-source">Source graph</label><select id="graph-sequence-source"></select>
    <label for="graph-sequence-file">Matching GFA file; sequences must be present in S records</label>
    <input id="graph-sequence-file" type="file" accept=".gfa,.gfa.gz">
  </details>
  <details id="graph-unmapped"><summary>Contigs without a usable graph mapping</summary><p id="graph-missing" class="note graph-detail"></p></details>
  <details><summary>Load graph data for an existing report</summary>
    <input id="graph-file" type="file" accept=".json,application/json">
  </details>
</dialog>
'''

VIEWER_JS = r'''
  var graphData=DATA.assemblyGraphs||{schema:'metahopper-graphs-1',graphs:[],contigs:{},unmapped:{},warnings:[]};
  var graphSelection=[],graphSvg=null,graphGroup=null,graphNodes=[],graphEdges=[],graphTransform={x:0,y:0,k:1};
  var graphNodeMap=new Map(),graphAdj=new Map(),graphIndex=new Map(),graphDrag=null;
  var graphPicked=new Set(),graphLocalFiles=new Map(),graphExportBusy=false;
  var SVG_NS='http://www.w3.org/2000/svg';
  function svgElement(tag,attrs,text){
    var element=document.createElementNS(SVG_NS,tag);
    Object.keys(attrs||{}).forEach(function(key){element.setAttribute(key,attrs[key]);});
    if(text!==undefined)element.textContent=text;
    return element;
  }
  function graphKey(graph,node){return JSON.stringify([graph,node]);}
  function graphMessage(message){el('graph-status').textContent=message;}
  function graphCoverage(node){return typeof node.depth==='number'&&Number.isFinite(node.depth)&&node.depth>=0?node.depth:null;}
  function graphSelectionStatus(){
    el('graph-selection-count').textContent=graphPicked.size+' nodes selected';
    ['graph-export-tsv','graph-export-fasta'].forEach(function(id){el(id).disabled=!graphPicked.size||graphExportBusy;});
    graphNodes.forEach(function(n){
      if(!n.element)return;
      var picked=graphPicked.has(n.key);
      n.element.setAttribute('aria-pressed',String(picked));
      n.element.setAttribute('data-selected',String(picked));
      n.selectionRing.setAttribute('visibility',picked?'visible':'hidden');
    });
  }
  function graphToggle(node){
    if(graphPicked.has(node.key))graphPicked.delete(node.key);else graphPicked.add(node.key);
    graphSelectionStatus();
  }
  function graphIndexData(data){
    if(!data||data.schema!=='metahopper-graphs-1'||!Array.isArray(data.graphs)||!data.contigs||typeof data.contigs!=='object')throw Error('Not a MetaHopper graph catalogue');
    if(data.stage&&DATA.assemblyGraphs&&DATA.assemblyGraphs.stage&&data.stage!==DATA.assemblyGraphs.stage)throw Error('Catalogue bin set does not match this report');
    if(data.run_name&&DATA.runName&&data.run_name!==DATA.runName)throw Error('Catalogue run name does not match this report');
    var index=new Map();
    data.graphs.forEach(function(graph){
      if(typeof graph.id!=='string'||index.has(graph.id)||!Array.isArray(graph.nodes)||!Array.isArray(graph.links))throw Error('Invalid or duplicate graph source');
      var nodes=new Map();
      graph.nodes.forEach(function(node){
        if(typeof node.id!=='string'||nodes.has(node.id)||!Number.isFinite(node.length)||node.length<0)throw Error('Invalid graph segment');
        nodes.set(node.id,node);
      });
      graph.links.forEach(function(edge){
        if(!nodes.has(edge.source)||!nodes.has(edge.target)||['+','-'].indexOf(edge.source_orient)<0||['+','-'].indexOf(edge.target_orient)<0||['L','J'].indexOf(edge.kind)<0)throw Error('Graph contains an invalid link');
      });
      index.set(graph.id,{data:graph,nodes:nodes});
    });
    Object.keys(data.contigs).forEach(function(cid){
      var mappings=data.contigs[cid];
      if(!Array.isArray(mappings)||!mappings.length)throw Error('Invalid contig mapping');
      mappings.forEach(function(mapping){
        var graph=index.get(mapping.graph);
        if(!graph||!Array.isArray(mapping.steps)||!mapping.steps.length||mapping.steps.some(function(step){return !Array.isArray(step)||!graph.nodes.has(step[0])||['+','-'].indexOf(step[1])<0;}))throw Error('Contig mapping references an absent segment');
      });
      var i=IDX[cid],length=data.lengths&&data.lengths[cid];
      if(i!==undefined&&length!==undefined&&num('length')[i]!==length)throw Error('Catalogue contig lengths do not match this report: '+cid);
    });
    graphIndex=index;
  }
  function graphApplyTransform(){
    if(graphGroup)graphGroup.setAttribute('transform','translate('+graphTransform.x+' '+graphTransform.y+') scale('+graphTransform.k+')');
  }
  function graphFit(){
    if(!graphNodes.length||!graphSvg)return;
    var w=el('graph-stage').clientWidth||1000,h=540,minX=Infinity,minY=Infinity,maxX=-Infinity,maxY=-Infinity;
    graphNodes.forEach(function(n){var half=Math.max(n.width/2,el('graph-labels').value==='yes'?n.id.length*3.5:0);minX=Math.min(minX,n.x-half-15);maxX=Math.max(maxX,n.x+half+15);minY=Math.min(minY,n.y-n.height/2-15);maxY=Math.max(maxY,n.y+n.height/2+35);});
    graphTransform.k=Math.min(2,(w-40)/Math.max(1,maxX-minX),(h-40)/Math.max(1,maxY-minY));
    graphTransform.x=(w-(maxX+minX)*graphTransform.k)/2;graphTransform.y=(h-(maxY+minY)*graphTransform.k)/2;
    graphApplyTransform();
  }
  function graphEdgePath(edge){
    var a=graphNodeMap.get(edge.a),b=graphNodeMap.get(edge.b);
    var ax=a.x+(edge.source_orient==='+'?a.width/2:-a.width/2),bx=b.x+(edge.target_orient==='+'?-b.width/2:b.width/2);
    if(a===b){var bend=45;return 'M '+ax+' '+a.y+' C '+(ax+40)+' '+(a.y-bend*2)+' '+(bx-40)+' '+(b.y-bend*2)+' '+bx+' '+b.y;}
    var offset=Math.max(40,Math.abs(bx-ax)/2),ac=ax+(edge.source_orient==='+'?offset:-offset),bc=bx+(edge.target_orient==='+'?-offset:offset);
    return 'M '+ax+' '+a.y+' C '+ac+' '+a.y+' '+bc+' '+b.y+' '+bx+' '+b.y;
  }
  function graphUpdatePositions(){
    graphNodes.forEach(function(n){n.element.setAttribute('transform','translate('+n.x+' '+n.y+')');});
    graphEdges.forEach(function(e){e.element.setAttribute('d',graphEdgePath(e));});
  }
  function graphLayout(){
    var visited=new Set(),components=[];
    graphNodes.slice().sort(function(a,b){return (b.owners.length-a.owners.length)||((graphAdj.get(b.key)||[]).length-(graphAdj.get(a.key)||[]).length)||a.key.localeCompare(b.key);}).forEach(function(seed){
      if(visited.has(seed.key))return;
      var queue=[[seed.key,0]],layers=[];visited.add(seed.key);
      for(var q=0;q<queue.length;q++){
        var key=queue[q][0],level=queue[q][1];(layers[level]=layers[level]||[]).push(graphNodeMap.get(key));
        (graphAdj.get(key)||[]).forEach(function(other){if(!visited.has(other)){visited.add(other);queue.push([other,level+1]);}});
      }
      components.push(layers);
    });
    var cx=0,cy=0,rowHeight=0;
    components.forEach(function(layers){
      var widths=layers.map(function(layer){return Math.max.apply(null,layer.map(function(n){return Math.max(n.width,el('graph-labels').value==='yes'?n.id.length*7:0);}));});
      var width=widths.reduce(function(total,w){return total+w+70;},0),height=Math.max(100,Math.max.apply(null,layers.map(function(x){return x.length;}))*85+30);
      if(cx&&cx+width>1400){cx=0;cy+=rowHeight+40;rowHeight=0;}
      var left=cx;
      layers.forEach(function(layer,level){layer.forEach(function(n,i){n.x=left+widths[level]/2;n.y=cy+40+(i+.5)*height/layer.length;});left+=widths[level]+70;});
      cx+=width+40;rowHeight=Math.max(rowHeight,height);
    });
  }
  function graphHideTooltip(){el('graph-tooltip').style.display='none';}
  function graphHover(node,event){
    var popup=el('graph-tooltip'),coverage=graphCoverage(node);
    popup.textContent=node.id+'\nLength: '+node.length.toLocaleString()+' bp\nCoverage: '+(coverage===null?'not available':coverage.toFixed(2)+'× ('+(node.depth_source==='mapped_contig'?'mapped contig':'GFA depth')+')')+
      (node.read_count!==undefined?'\nRead count: '+node.read_count:'')+(node.kmer_count!==undefined?'\nK-mer count: '+node.kmer_count:'')+
      '\nSource: '+node.graph+'\nReport contigs: '+(node.reportContigs.join(', ')||'context node');
    popup.style.display='block';
    popup.style.left=Math.max(4,Math.min(event.clientX+14,(window.innerWidth||1200)-(popup.offsetWidth||320)-8))+'px';
    popup.style.top=Math.max(4,Math.min(event.clientY+12,(window.innerHeight||800)-(popup.offsetHeight||170)-8))+'px';
  }
  function renderGraph(){
    var priorPicked=new Set(graphPicked);
    graphHideTooltip();graphPicked.clear();el('graph-export-status').textContent='';
    el('graph-stage').innerHTML='';el('graph-download').disabled=true;graphSvg=null;graphNodes=[];graphEdges=[];graphSelectionStatus();
    if(el('graph-sources'))el('graph-sources').innerHTML='';
    try{graphIndexData(graphData);}catch(error){graphMessage(error.message);return;}
    var seeds=new Set(),owners=new Map(),missing=[];
    graphSelection.forEach(function(cid){
      var mappings=graphData.contigs[cid];
      if(!mappings){missing.push(cid+': '+((graphData.unmapped||{})[cid]||'no graph mapping'));return;}
      mappings.forEach(function(mapping){mapping.steps.forEach(function(step){var key=graphKey(mapping.graph,step[0]);seeds.add(key);if(!owners.has(key))owners.set(key,[]);if(owners.get(key).indexOf(cid)<0)owners.get(key).push(cid);});});
    });
    if(el('graph-sources')){
      var sourceNames=new Set();graphSelection.forEach(function(cid){(graphData.contigs[cid]||[]).forEach(function(m){sourceNames.add(m.graph);});});
      sourceNames.forEach(function(path){
        var compressed='_compressed/'+path+'.gz';
        var asset=hasCloudAsset(path)?path:hasCloudAsset(compressed)?compressed:hasCloudAsset(path+'.gz')?path+'.gz':null;
        if(!asset)return;
        var link=document.createElement('a');link.textContent='Download '+path+(asset.endsWith('.gz')&&!path.endsWith('.gz')?' (gzip)':'');link.setAttribute('href',asset);link.setAttribute('data-sample-asset',asset);link.setAttribute('download','');
        el('graph-sources').appendChild(link);el('graph-sources').appendChild(document.createTextNode(' '));
      });
    }
    el('graph-missing').textContent=missing.join('\n')||'All selected contigs have graph mappings.';
    el('graph-unmapped').open=missing.length>0;
    var warn=(graphData.warnings||[]).length?' '+graphData.warnings.join(' '):'';
    if(!seeds.size){graphMessage('No source graph mapping is available for the '+graphSelection.length+' selected contig(s). Rebuild this report on the run directory or load its graph catalogue below.'+warn);return;}
    var limit=Number(el('graph-limit').value)||500;
    var adj=new Map(),edgePool=[],activeSources=new Set();
    seeds.forEach(function(key){activeSources.add(JSON.parse(key)[0]);});
    graphIndex.forEach(function(graph,gid){if(!activeSources.has(gid))return;graph.data.links.forEach(function(edge){
      var a=graphKey(gid,edge.source),b=graphKey(gid,edge.target);
      if(!adj.has(a))adj.set(a,[]);if(!adj.has(b))adj.set(b,[]);adj.get(a).push(b);adj.get(b).push(a);
      edgePool.push(Object.assign({a:a,b:b,graph:gid},edge));
    });});
    var unseen=new Set(seeds),components=[];
    while(unseen.size){
      var start=unseen.values().next().value,queue=[start],seen=new Set([start]),members=[];
      for(var at=0;at<queue.length;at++){
        var key=queue[at];if(unseen.delete(key))members.push(key);
        (adj.get(key)||[]).forEach(function(other){if(!seen.has(other)){seen.add(other);queue.push(other);}});
      }
      components.push({seeds:members.sort(),nodes:seen.size});
    }
    components.sort(function(a,b){return b.seeds.length-a.seeds.length||a.seeds[0].localeCompare(b.seeds[0]);});
    var componentSelect=el('graph-component'),componentValue=componentSelect.value||'all';
    componentSelect.innerHTML='';
    [['all','All selected components ('+components.length+')']].concat(components.map(function(c,i){return [String(i),'Component '+(i+1)+' · '+c.seeds.length+' selected segments · '+c.nodes+' catalogue nodes'];})).forEach(function(pair){var option=document.createElement('option');option.value=pair[0];option.textContent=pair[1];componentSelect.appendChild(option);});
    componentSelect.value=componentValue==='all'||components[Number(componentValue)]?componentValue:'all';
    el('graph-component-status').textContent=graphSelection.length+' selected contigs span '+components.length+' connected component(s) in the available catalogue. Explore one component, then add one-link context as needed.';
    if(componentSelect.value!=='all')seeds=new Set(components[Number(componentSelect.value)].seeds);
    if(seeds.size>limit){graphMessage(seeds.size+' selected segments exceed the '+limit+' node limit. Choose a component, select fewer contigs or increase the node limit. No selected segments have been silently dropped.');return;}
    var chosen=new Set(seeds);
    var frontier=Array.from(seeds),omitted=new Set();
    for(var hop=0;hop<Number(el('graph-hops').value);hop++){
      var next=[];
      frontier.forEach(function(key){(adj.get(key)||[]).forEach(function(other){
        if(chosen.has(other))return;if(chosen.size>=limit){omitted.add(other);return;}chosen.add(other);next.push(other);
      });});frontier=next;
    }
    graphNodeMap=new Map();graphAdj=new Map();
    chosen.forEach(function(key){
      var parts=JSON.parse(key),original=graphIndex.get(parts[0]).nodes.get(parts[1]);
      var node=Object.assign({},original,{key:key,graph:parts[0],owners:owners.get(key)||[]});
      graphNodes.push(node);graphNodeMap.set(key,node);graphAdj.set(key,[]);
      if(priorPicked.has(key))graphPicked.add(key);
    });
    var maxLength=Math.max.apply(null,graphNodes.map(function(n){return n.length;}))||1;
    var maxCoverage=Math.max.apply(null,graphNodes.map(function(n){return graphCoverage(n)||0;}))||1;
    graphNodes.forEach(function(n){n.width=n.length>0?360*n.length/maxLength:1;n.height=6+24*Math.sqrt((graphCoverage(n)||0)/maxCoverage);});
    graphNodes.forEach(function(n){n.reportContigs=[];});
    Object.keys(graphData.contigs).forEach(function(cid){graphData.contigs[cid].forEach(function(m){m.steps.forEach(function(step){
      var n=graphNodeMap.get(graphKey(m.graph,step[0]));if(n&&n.reportContigs.indexOf(cid)<0)n.reportContigs.push(cid);
    });});});
    var sequenceSource=el('graph-sequence-source');sequenceSource.innerHTML='';
    Array.from(activeSources).forEach(function(source){var option=document.createElement('option');option.value=source;option.textContent=source;sequenceSource.appendChild(option);});
    graphEdges=edgePool.filter(function(edge){return chosen.has(edge.a)&&chosen.has(edge.b);});
    graphEdges.forEach(function(edge){graphAdj.get(edge.a).push(edge.b);graphAdj.get(edge.b).push(edge.a);});
    graphLayout();
    var width=el('graph-stage').clientWidth||1000;
    graphSvg=svgElement('svg',{xmlns:SVG_NS,viewBox:'0 0 '+width+' 540',role:'img','aria-label':'Assembly graph from GFA segments and links'});
    var defs=svgElement('defs'),pattern=svgElement('pattern',{id:'graph-shared',width:8,height:8,patternUnits:'userSpaceOnUse'});
    pattern.appendChild(svgElement('rect',{width:8,height:8,fill:'#e2e8f0'}));pattern.appendChild(svgElement('path',{d:'M0 8L8 0',stroke:'#334155','stroke-width':2}));defs.appendChild(pattern);graphSvg.appendChild(defs);
    graphGroup=svgElement('g');graphSvg.appendChild(graphGroup);
    graphEdges.forEach(function(edge){
      var a=graphCoverage(graphNodeMap.get(edge.a)),b=graphCoverage(graphNodeMap.get(edge.b));
      var thickness=1+(a===null||b===null?0:5*Math.sqrt(Math.min(a,b)/maxCoverage));
      var path=svgElement('path',{fill:'none',stroke:edge.kind==='J'?'#b45309':'#94a3b8','stroke-width':thickness,'stroke-dasharray':edge.kind==='J'?'6 4':''});
      path.appendChild(svgElement('title',{},edge.source+edge.source_orient+' -> '+edge.target+edge.target_orient+'; '+edge.kind+' '+edge.overlap+'; width uses endpoint coverage, not link support; '+edge.graph));
      edge.element=path;graphGroup.appendChild(path);
    });
    graphNodes.forEach(function(node){
      var group=svgElement('g',{'class':'graph-node','data-segment':node.id,'data-source':node.graph,role:'button',tabindex:0,'aria-label':'Select '+node.id+'; '+node.length+' bp'});
      var colours=Array.from(new Set(node.owners.map(function(cid){return IDX[cid]===undefined?'#64748b':pointColour(IDX[cid]);})));
      var fill=colours.length>1?'url(#graph-shared)':colours[0]||'#d1d9e0';
      group.appendChild(svgElement('rect',{x:-node.width/2,y:-node.height/2,width:node.width,height:node.height,rx:Math.min(4,node.width/2),fill:fill,stroke:node.owners.length?'#16222b':'#94a3b8','stroke-width':1}));
      // A larger invisible target keeps short, correctly scaled segments usable.
      var hitWidth=Math.max(12,node.width);
      group.appendChild(svgElement('rect',{x:-hitWidth/2,y:-Math.max(12,node.height/2),width:hitWidth,height:Math.max(24,node.height),fill:'transparent'}));
      node.selectionRing=svgElement('rect',{x:-hitWidth/2-3,y:-node.height/2-4,width:hitWidth+6,height:node.height+8,rx:5,fill:'none',stroke:'#E8873A','stroke-width':3,'vector-effect':'non-scaling-stroke',visibility:'hidden'});
      group.appendChild(node.selectionRing);
      if(el('graph-labels').value==='yes')group.appendChild(svgElement('text',{x:0,y:node.height/2+18,'text-anchor':'middle','font-size':11,fill:'#334155'},node.id));
      group.onpointerenter=group.onpointermove=function(event){if(!graphDrag)graphHover(node,event);};
      group.onpointerleave=graphHideTooltip;
      group.onfocus=function(){var box=group.getBoundingClientRect();graphHover(node,{clientX:box.left,clientY:box.top});};group.onblur=graphHideTooltip;
      group.onkeydown=function(event){if(event.key===' '||event.key==='Enter'){event.preventDefault();graphToggle(node);}};
      group.onpointerdown=function(event){if(event.button!==undefined&&event.button!==0)return;event.stopPropagation();graphHideTooltip();graphDrag={node:node,x:event.clientX,y:event.clientY,moved:0};graphSvg.setPointerCapture(event.pointerId);};
      group.onclick=function(event){if(!event.detail)graphToggle(node);};node.element=group;graphGroup.appendChild(group);
    });
    graphSvg.onpointerdown=function(event){if(event.button!==undefined&&event.button!==0)return;graphHideTooltip();graphDrag={x:event.clientX,y:event.clientY,moved:0};graphSvg.setPointerCapture(event.pointerId);};
    graphSvg.onpointermove=function(event){
      if(!graphDrag)return;var dx=event.clientX-graphDrag.x,dy=event.clientY-graphDrag.y;graphDrag.x=event.clientX;graphDrag.y=event.clientY;
      graphDrag.moved+=Math.abs(dx)+Math.abs(dy);
      if(graphDrag.node){graphDrag.node.x+=dx/graphTransform.k;graphDrag.node.y+=dy/graphTransform.k;graphUpdatePositions();}
      else{graphTransform.x+=dx;graphTransform.y+=dy;graphApplyTransform();}
    };
    graphSvg.onpointerup=function(event){
      if(graphDrag&&graphDrag.node){
        // Pointer capture retargets the click to the SVG, so select on release.
        if(graphDrag.moved<=4)graphToggle(graphDrag.node);
      }
      graphDrag=null;
    };
    graphSvg.onpointercancel=graphSvg.onlostpointercapture=function(){graphDrag=null;};
    graphSvg.addEventListener('wheel',function(event){
      event.preventDefault();graphHideTooltip();var rect=graphSvg.getBoundingClientRect(),x=(event.clientX-rect.left)*width/rect.width,y=(event.clientY-rect.top)*540/rect.height,old=graphTransform.k;
      graphTransform.k=Math.max(.02,Math.min(20,old*Math.exp(-event.deltaY*.0015)));
      graphTransform.x=x-(x-graphTransform.x)*graphTransform.k/old;graphTransform.y=y-(y-graphTransform.y)*graphTransform.k/old;graphApplyTransform();
    },{passive:false});
    el('graph-stage').appendChild(graphSvg);graphUpdatePositions();graphFit();graphSelectionStatus();el('graph-download').disabled=false;
    var mapped=graphSelection.length-missing.length,sources=new Set(graphNodes.map(function(n){return n.graph;}));
    graphMessage(mapped+' / '+graphSelection.length+' selected contigs mapped; '+sources.size+' source graph(s); '+graphNodes.length+' segments; '+graphEdges.length+' links.'+
      (omitted.size?' Neighbourhood truncated at '+limit+' nodes.':'')+(!graphEdges.length?' No links connect the displayed segments in the source GFA.':'')+warn);
  }
  var cloudGraphLoaded=false,cloudGraphPending=null;
  el('graph-open').onclick=async function(){
    graphPicked.clear();graphSelection=Array.from(selected);el('graph-component').value='all';
    if(graphSelection.length>=100){el('graph-hops').value='0';el('graph-labels').value='no';}
    el('graph-dialog').showModal();
    if(!cloudGraphLoaded&&hasCloudAsset('assembly_graphs.'+(graphData.stage||'final')+'.json')&&
       (!graphData.graphs.length||typeof window.metahopperPortableFile!=='function')){
      graphMessage('Loading this sample’s assembly graphs from S3…');
      try{
        if(!cloudGraphPending)cloudGraphPending=cloudAsset('assembly_graphs.'+(graphData.stage||'final')+'.json');
        var buffer=await cloudGraphPending;
        var incoming=JSON.parse(new TextDecoder().decode(buffer));graphIndexData(incoming);graphData=incoming;cloudGraphLoaded=true;
      }catch(error){cloudGraphPending=null;graphMessage('Cloud graph unavailable: '+error.message);return;}
    }
    renderGraph();
  };
  el('graph-close').onclick=function(){graphHideTooltip();el('graph-dialog').close();};
  el('graph-dialog').addEventListener('close',graphHideTooltip);
  ['graph-hops','graph-limit','graph-labels','graph-component'].forEach(function(id){el(id).onchange=renderGraph;});
  el('graph-fit').onclick=graphFit;
  el('graph-download').onclick=function(){
    if(!graphSvg)return;var svg=new XMLSerializer().serializeToString(graphSvg);download(new Blob([svg],{type:'image/svg+xml'}),'selected_assembly_graph.svg');
  };
  el('graph-select-all').onclick=function(){graphNodes.forEach(function(n){graphPicked.add(n.key);});graphSelectionStatus();};
  el('graph-select-none').onclick=function(){graphPicked.clear();graphSelectionStatus();};
  el('graph-sequence-file').onchange=function(){
    var file=this.files&&this.files[0],source=el('graph-sequence-source').value;
    if(file&&source){graphLocalFiles.set(source,file);el('graph-export-status').textContent='Using '+file.name+' for '+source;}
  };
  function graphPickedNodes(){return graphNodes.filter(function(n){return graphPicked.has(n.key);});}
  el('graph-export-tsv').onclick=function(){
    var rows=[['source_graph','segment','length_bp','coverage','coverage_source','report_contigs']];
    graphPickedNodes().forEach(function(n){rows.push([n.graph,n.id,n.length,graphCoverage(n)===null?'':graphCoverage(n),graphCoverage(n)===null?'':n.depth_source||'GFA_depth',n.reportContigs.join('|')]);});
    download(new Blob([rows.map(function(row){return row.map(function(value){return String(value).replace(/[\t\r\n]/g,' ');}).join('\t');}).join('\n')+'\n'],{type:'text/tab-separated-values'}),'selected_graph_nodes.tsv');
  };
  async function graphReadSequences(file,wanted){
    var stream=file.stream();
    if(/\.gz$/i.test(file.name||'')){
      if(typeof DecompressionStream==='undefined')throw Error('Decompress the local GFA before loading it in this browser.');
      stream=stream.pipeThrough(new DecompressionStream('gzip'));
    }
    var reader=stream.getReader(),decoder=new TextDecoder(),tail='',seqs=new Map(),seen=new Set();
    function line(text){
      if(text.slice(0,2)!=='S\t')return;
      var fields=text.replace(/\r$/,'').split('\t'),id=fields[1];
      if(!wanted.has(id))return;
      if(seen.has(id))throw Error('Duplicate segment '+id+' in '+file.name);seen.add(id);
      var seq=(fields[2]||'').toUpperCase();
      if(seq==='*')return;
      if(!seq||!/^[ACGTRYSWKMBDHVN]+$/.test(seq)||seq.length!==wanted.get(id).length)throw Error('Source sequence does not match segment '+id);
      seqs.set(id,seq);
    }
    try{
      while(true){
        var chunk=await reader.read();
        tail+=decoder.decode(chunk.value||new Uint8Array(),{stream:!chunk.done});
        var lines=tail.split('\n');tail=lines.pop();lines.forEach(line);
        if(chunk.done){if(tail)line(tail);break;}
      }
    }finally{await reader.cancel();reader.releaseLock();}
    return seqs;
  }
  el('graph-export-fasta').onclick=async function(){
    var nodes=graphPickedNodes();if(!nodes.length||graphExportBusy)return;
    graphExportBusy=true;graphSelectionStatus();el('graph-export-status').textContent='Reading selected segment sequences…';
    var sequences=new Map(),groups=new Map(),exportData=graphData,exportNodes=new Map(nodes.map(function(n){return [n.key,n];}));
    nodes.forEach(function(n){if(!groups.has(n.graph))groups.set(n.graph,new Map());groups.get(n.graph).set(n.id,n);});
    try{
      for(var entry of groups){
        var source=entry[0],wanted=entry[1],file=graphLocalFiles.get(source);
        if(!file&&typeof window.metahopperPortableFile==='function')file=window.metahopperPortableFile(source);
        if(!file){
          var logical=[source,'_compressed/'+source+'.gz',source+'.gz'].find(function(path){return hasCloudAsset(path)&&!assets.files[path].downloadOnly;});
          if(logical)file=new File([await cloudAsset(logical)],logical);
        }
        if(file){var found=await graphReadSequences(file,wanted);found.forEach(function(seq,id){sequences.set(graphKey(source,id),seq);});}
      }
      // Single-segment report contigs can supply exact source sequences, including
      // their recorded strand. Multi-segment paths cannot be exported this way.
      var aliases=new Map(),wantedContigs=new Set();
      Object.keys(exportData.contigs).forEach(function(cid){exportData.contigs[cid].forEach(function(m){
        if(m.steps.length!==1)return;
        var key=graphKey(m.graph,m.steps[0][0]),node=exportNodes.get(key);
        if(node&&!sequences.has(key)&&exportData.lengths&&exportData.lengths[cid]===node.length){
          if(!aliases.has(cid))aliases.set(cid,[]);aliases.get(cid).push([key,m.steps[0][1]]);wantedContigs.add(cid);
        }
      });});
      if(wantedContigs.size){
        var files=Array.prototype.slice.call(el('fa').files||[]);
        if(!files.length&&hasCloudAsset(cloudFasta)&&!assets.files[cloudFasta].downloadOnly)files=[new File([await cloudAsset(cloudFasta)],'report.fasta')];
        for(var fastaFile of files){
          if(/\.gz$/i.test(fastaFile.name))continue;
          await new Promise(function(resolve,reject){readFastaSubset(fastaFile,wantedContigs,function(cid,seq){
            aliases.get(cid).forEach(function(alias){
              var n=exportNodes.get(alias[0]);if(seq.length!==n.length)return;
              if(alias[1]==='-'){
                var complements={A:'T',T:'A',C:'G',G:'C',R:'Y',Y:'R',S:'S',W:'W',K:'M',M:'K',B:'V',V:'B',D:'H',H:'D',N:'N'};
                sequences.set(alias[0],seq.toUpperCase().split('').reverse().map(function(c){return complements[c]||c;}).join(''));
              }else sequences.set(alias[0],seq.toUpperCase());
            });
          },resolve,reject);});
        }
      }
      var missing=nodes.filter(function(n){return !sequences.has(n.key);});
      if(missing.length)throw Error(missing.length+' selected segment sequence(s) unavailable. Load the matching source GFA above (S records must contain sequences). No partial FASTA was exported.');
      var text=nodes.map(function(n,i){return '>node_'+(i+1)+' segment='+encodeURIComponent(n.id)+' source='+encodeURIComponent(n.graph)+' length='+n.length+' coverage='+(graphCoverage(n)===null?'NA':graphCoverage(n))+'\n'+wrap(sequences.get(n.key))+'\n';}).join('');
      download(new Blob([text],{type:'text/plain'}),'selected_graph_nodes.fasta');
      el('graph-export-status').textContent='Exported '+nodes.length+' selected nodes in source-segment orientation.';
    }catch(error){el('graph-export-status').textContent='FASTA export failed: '+(error.message||error);}
    finally{graphExportBusy=false;graphSelectionStatus();}
  };
  el('graph-file').onchange=async function(){
    var file=this.files&&this.files[0];if(!file)return;
    if(file.size>100*1024*1024){graphMessage('Catalogue exceeds the 100 MB local-load limit. Build a smaller source catalogue.');return;}
    try{var data=JSON.parse(await file.text());graphIndexData(data);graphData=data;graphPicked.clear();renderGraph();}catch(error){graphMessage('Graph catalogue could not be loaded: '+error.message);}
  };
'''


if __name__ == '__main__':
    main()



