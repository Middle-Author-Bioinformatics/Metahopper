#!/usr/bin/env python3
"""Secondary candidate binning of saved prokaryotic contigs; canonical bins stay intact."""
from __future__ import annotations

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import argparse
from collections import Counter
from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import zipfile

from helper_script.metahopper_graph import fasta

RANKS = ('domain', 'phylum', 'class', 'order', 'family', 'genus', 'species')
UNKNOWN = {'', 'NA', 'N/A', 'Unclassified', 'unclassified', 'unknown', 'Unknown'}
METHODS = ('metabat2', 'comebin', 'taxvamb')


def now(): return datetime.now(timezone.utc).isoformat()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''): h.update(block)
    return h.hexdigest()


def atomic_json(path, value):
    path = Path(path)
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as handle:
        json.dump(value, handle, indent=2); handle.write('\n'); temp = Path(handle.name)
    temp.replace(path)


def table(path, rows, fields):
    with Path(path).open('w', newline='') as handle:
        out = csv.DictWriter(handle, fields, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        out.writeheader(); out.writerows(rows)


def read_table(path, required):
    with Path(path).open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not set(required) <= set(reader.fieldnames or []):
            raise ValueError(str(path) + ': missing required columns ' + ', '.join(required))
        rows = list(reader)
    if any(None in row for row in rows): raise ValueError('Malformed TSV: ' + str(path))
    return rows


def within(path, root):
    path, root = Path(path).resolve(), Path(root).resolve()
    if not path.is_relative_to(root): raise ValueError('File points outside its result directory: ' + str(path))
    return path


@contextmanager
def locked(output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / '.binning.lock').open('a+') as handle:
        try: fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc: raise ValueError('Another binning operation is using ' + str(output)) from exc
        try: yield
        finally: fcntl.flock(handle, fcntl.LOCK_UN)


def completed_run(root):
    root = Path(root).resolve()
    record = json.loads((root / 'run.json').read_text())
    if record.get('status') != 'completed':
        raise ValueError('Finish the main analysis first: ' + str(root))
    return record


def selection(row, length, minimum, include_unclassified):
    """Require positive prokaryotic evidence, not merely the absence of an eukaryote label."""
    domain, tiara = row.get('domain', ''), row.get('tiara_class', '').lower()
    if domain == 'Eukaryota' or row.get('kingdom') in ('Metazoa', 'Viridiplantae'):
        return False, 'eukaryotic_taxonomy'
    if tiara in ('eukarya', 'eukaryote', 'eukaryota', 'organelle', 'mitochondrion', 'plastid'):
        if domain not in ('Bacteria', 'Archaea'): return False, 'eukaryotic_or_organelle_prediction'
    if domain == 'Viruses': return False, 'viral_taxonomy'
    if row.get('excluded_animal_plant', '').lower() == 'true': return False, 'excluded_animal_plant'
    if length < minimum: return False, 'below_minimum_length'
    if domain in ('Bacteria', 'Archaea'): return True, 'prokaryotic_taxonomy'
    if include_unclassified and domain in UNKNOWN and tiara in ('prokarya', 'prokaryote', 'bacteria', 'archaea'):
        return True, 'unclassified_with_prokaryotic_tiara_prediction'
    return False, 'no_positive_prokaryotic_evidence'


def taxonomy_path(row):
    labels = []
    for rank in RANKS:
        value = row.get(rank, '')
        if value in UNKNOWN: break  # Never slide a genus into a missing phylum/class position.
        if any(c in value for c in ';\t\r\n'): raise ValueError('Invalid taxonomy label: ' + value)
        labels.append(value)
    return ';'.join(labels)


def prepare(root, output, minimum=2500, include_unclassified=False):
    completed_run(root)
    root, output = Path(root).resolve(), Path(output).resolve()
    assembly = root / 'final/assembly/consolidated_contigs.fasta'
    if not assembly.is_file(): assembly = root / 'final/assembly/contigs.fasta'
    classification = root / 'final/classification/contig_classification.tsv'
    provenance = root / 'final/assembly/contig_provenance.tsv'
    for path in (assembly, classification): within(path, root)
    context = dict(run=str(root), assembly_sha256=sha(assembly), classification_sha256=sha(classification),
                   provenance_sha256=sha(within(provenance, root)) if provenance.is_file() else None,
                   min_contig_length=minimum, include_unclassified=include_unclassified)
    manifest = output / 'input_manifest.json'
    if manifest.exists():
        previous = load_inputs(output)
        if previous['context'] != context:
            raise ValueError('Prepared inputs/settings changed; choose a new -o directory to preserve existing bin versions')
        print('Reuse prepared inputs: ' + str(output), flush=True)
        return previous
    if any(p.name != '.binning.lock' for p in output.iterdir()):
        raise ValueError('Output is not empty and has no verified input manifest; choose a new directory')
    rows = read_table(classification, ['contig', 'length_bp', 'domain'])
    classes = {r['contig']: r for r in rows}
    if len(classes) != len(rows): raise ValueError('Duplicate contigs in classification table')
    sources = read_table(provenance, ['final_contig', 'source_type', 'source_bin', 'source_record']) if provenance.is_file() else []
    source_map = {r['final_contig']: r for r in sources}
    if len(source_map) != len(sources): raise ValueError('Duplicate contigs in source provenance')
    audit, selected, seen = [], [], set()
    with (output / 'contigs.fasta').open('w') as target:
        for cid, seq in fasta(assembly):
            if cid in seen: raise ValueError('Duplicate assembly identifier: ' + cid)
            seen.add(cid)
            row = classes.get(cid)
            if row is None: raise ValueError('Contig missing from final classification: ' + cid)
            if int(row['length_bp']) != len(seq): raise ValueError('Classification length differs from FASTA: ' + cid)
            keep, reason = selection(row, len(seq), minimum, include_unclassified)
            audit.append(dict(contig=cid, length_bp=len(seq), included=keep, reason=reason,
                              domain=row.get('domain', ''), tiara=row.get('tiara_class', '')))
            if keep:
                selected.append(dict(contig=cid, length_bp=len(seq), predictions=taxonomy_path(row),
                                     genus=row.get('genus', ''), original_source_type=source_map.get(cid, {}).get('source_type', 'unknown'),
                                     source_bin=source_map.get(cid, {}).get('source_bin', ''), source_record=source_map.get(cid, {}).get('source_record', '')))
                target.write('>' + cid + '\n' + seq + '\n')
    if set(classes) != seen: raise ValueError('Classification and final FASTA contain different contig identifiers')
    if sources and set(source_map) != seen: raise ValueError('Source provenance and final FASTA identifiers differ')
    table(output / 'selection.tsv', audit, ['contig', 'length_bp', 'included', 'reason', 'domain', 'tiara'])
    if not selected: raise ValueError('No eligible prokaryotic contigs at this minimum length; inspect selection.tsv')
    table(output / 'contigs.tsv', selected, ['contig', 'length_bp', 'predictions', 'genus', 'original_source_type', 'source_bin', 'source_record'])
    table(output / 'taxonomy.tsv', [dict(contigs=r['contig'], predictions=r['predictions']) for r in selected], ['contigs', 'predictions'])
    filenames = ['contigs.fasta', 'contigs.tsv', 'taxonomy.tsv', 'selection.tsv']
    if sources:
        shutil.copyfile(provenance, output / 'source_provenance.tsv'); filenames.append('source_provenance.tsv')
    result = dict(schema='metahopper-secondary-binning-1', prepared_utc=now(), context=context,
                  selected_contigs=len(selected), selected_bp=sum(r['length_bp'] for r in selected),
                  selection_counts=dict(Counter(r['reason'] for r in audit)),
                  files={name: sha(output / name) for name in filenames},
                  note='Candidate bin versions only. Bacteria/Archaea by saved classification; taxonomy is predicted, not proof. No canonical files changed.')
    atomic_json(manifest, result)
    print(f'Prepared {len(selected)} contigs ({result["selected_bp"]:,} bp): {output}', flush=True)
    return result


def load_inputs(output):
    data = json.loads((output / 'input_manifest.json').read_text())
    if data.get('schema') != 'metahopper-secondary-binning-1': raise ValueError('Unrecognized binning input manifest')
    for name, checksum in data['files'].items():
        if sha(within(output / name, output)) != checksum: raise ValueError('Prepared file changed: ' + name)
    root = Path(data['context']['run'])
    completed_run(root)
    assembly = root / 'final/assembly/consolidated_contigs.fasta'
    if not assembly.is_file(): assembly = root / 'final/assembly/contigs.fasta'
    if (sha(assembly) != data['context']['assembly_sha256'] or
            sha(root / 'final/classification/contig_classification.tsv') != data['context']['classification_sha256']):
        raise ValueError('Main run changed since preparation; use a new output directory')
    expected = data['context'].get('provenance_sha256')
    if expected and sha(root / 'final/assembly/contig_provenance.tsv') != expected:
        raise ValueError('Main run source provenance changed since preparation')
    return data


def config_tools(path):
    if path is None: return {}
    data = json.loads(Path(path).expanduser().read_text())
    return data.get('tools', {})


def prefix(tools, name):
    value = tools.get(name, ['run_comebin.sh'] if name == 'comebin' else [name])
    if not isinstance(value, list) or not value or not all(isinstance(v, str) and v for v in value):
        raise ValueError('tools.' + name + ' must be an executable-prefix array')
    if not shutil.which(value[0]): raise ValueError('Executable missing: ' + value[0] + ' (tools.' + name + ')')
    return value


def probe(tools, name, args, required=()):
    cmd = prefix(tools, name) + list(args)
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=90)
    if result.returncode not in (0, 1) or any(flag not in result.stdout for flag in required):
        raise ValueError('Incompatible/unavailable ' + name + ': ' + result.stdout[-2500:])
    return dict(command=prefix(tools, name), help_sha256=hashlib.sha256(result.stdout.encode()).hexdigest(),
                version_output=result.stdout[:1000])


def check_method(tools, method):
    if method == 'metabat2':
        return dict(metabat2=probe(tools, 'metabat2', ['--help'], ['--minContig', '--minClsSize', '--seed']),
                    depth=probe(tools, 'jgi_summarize_bam_contig_depths', ['--help'], ['--outputDepth']))
    if method == 'taxvamb':
        return dict(vamb=probe(tools, 'vamb', ['bin', 'taxvamb', '--help'], ['--taxonomy', '--bamdir', '--minfasta', '--seed']))
    return dict(comebin=probe(tools, 'comebin', ['-h'], ['-a', '-o', '-p', '-d', '-s']))


def run_command(command, logfile, commands_file):
    with commands_file.open('a') as history:
        history.write(json.dumps(dict(time=now(), command=[str(x) for x in command])) + '\n')
    with logfile.open('a') as handle:
        handle.write('$ ' + shlex.join([str(x) for x in command]) + '\n'); handle.flush()
        subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)


def read_libraries(roots):
    from helper_script._internal.metahopper_reads import load_qc
    from helper_script._internal.metahopper_host import load_host_reads
    result = []
    if len({Path(r).resolve().name for r in roots}) != len(roots): raise ValueError('Coverage sample folder names must be unique')
    for root in roots:
        root = Path(root).resolve(); manifest = completed_run(root)
        host = manifest.get('arguments', {}).get('host')
        reads = load_host_reads(root) if host else load_qc(root)
        if not reads: raise ValueError('No retained reads for ' + str(root))
        fingerprints = []
        for path in reads:
            within(path, root)
            stat = path.stat()
            fingerprints.append(dict(path=str(path), size=stat.st_size, mtime_ns=stat.st_mtime_ns))
        result.append(dict(sample=root.name, run=str(root), reads=reads, files=fingerprints, host_filtered=bool(host)))
    return result


def check_bam(path, ids, lengths):
    import pysam
    pysam.quickcheck(str(path))
    with pysam.AlignmentFile(str(path), 'rb') as bam:
        if bam.header.to_dict().get('HD', {}).get('SO') != 'coordinate': raise ValueError('BAM is not coordinate sorted: ' + str(path))
        if list(bam.references) != ids or list(bam.lengths) != lengths:
            raise ValueError('BAM reference identifiers/order/lengths do not match prepared contigs: ' + str(path))


def verify_bams(output, mapping):
    actual = {p.name for p in (output / 'bams').glob('*.bam')}
    if actual != set(mapping['bam_files']):
        raise ValueError('BAM directory contains missing or untracked libraries; use a new workspace')
    records = list(fasta(output / 'contigs.fasta'))
    for name, checksum in mapping['bam_files'].items():
        path = within(output / 'bams' / name, output)
        if sha(path) != checksum: raise ValueError('Cached BAM changed: ' + name)
        check_bam(path, [r[0] for r in records], [len(r[1]) for r in records])
        if not Path(str(path) + '.bai').is_file(): raise ValueError('BAM index is missing: ' + str(path))


def mapping_inputs(output, tools, roots):
    prepared = load_inputs(output)
    libraries = read_libraries(roots or [prepared['context']['run']])
    identities = {n: probe(tools, n, ['--version']) for n in ('minimap2', 'samtools')}
    context = dict(reference_sha256=prepared['files']['contigs.fasta'], tools=identities,
                   libraries=[{k: v for k, v in lib.items() if k != 'reads'} for lib in libraries], mapping='minimap2-sr-primary-v1')
    return libraries, context


def map_reads(output, tools, roots, threads):
    libraries, context = mapping_inputs(output, tools, roots)
    manifest = output / 'mapping.json'
    records = list(fasta(output / 'contigs.fasta')); ids = [r[0] for r in records]; lengths = [len(r[1]) for r in records]
    if manifest.is_file():
        previous = json.loads(manifest.read_text())
        if previous.get('context') != context: raise ValueError('Coverage inputs/tools changed; choose a new -o directory')
        verify_bams(output, previous)
        print('Reuse retained-read mapping', flush=True)
        return previous
    bams = output / 'bams'; bams.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='mapping-', dir=output))
    history, log = output / 'commands.jsonl', output / 'mapping.log'
    try:
        index = work / 'reference.mmi'
        run_command(prefix(tools, 'minimap2') + ['-I', '16G', '-d', str(index), str(output / 'contigs.fasta')], log, history)
        for lib in libraries:
            print('Mapping retained streams: ' + lib['sample'], flush=True)
            lanes = []
            for i, lane in enumerate(lib['reads'].lanes):
                bam = work / f'lane-{i}.bam'; lanes.append(bam)
                align = prefix(tools, 'minimap2') + ['-t', str(threads), '-ax', 'sr', '--secondary=no', str(index), *map(str, lane)]
                view = prefix(tools, 'samtools') + ['view', '-b', '-F', '2308', '-']
                sort = prefix(tools, 'samtools') + ['sort', '-@', str(max(1, threads // 4)), '-m', '512M', '-o', str(bam), '-']
                # Explicit pipeline: inspect every exit status and kill upstream on failure.
                with log.open('a') as handle, history.open('a') as cmdlog:
                    cmdlog.write(json.dumps(dict(time=now(), pipeline=[align, view, sort])) + '\n')
                    p = subprocess.Popen(align, stdout=subprocess.PIPE, stderr=handle)
                    q = z = None
                    try:
                        q = subprocess.Popen(view, stdin=p.stdout, stdout=subprocess.PIPE, stderr=handle)
                        p.stdout.close()
                        z = subprocess.Popen(sort, stdin=q.stdout, stdout=handle, stderr=handle)
                        q.stdout.close()
                        codes = [z.wait(), q.wait(), p.wait()]
                        if any(codes): raise ValueError(f'Mapping/filtering/sorting failed ({codes}); inspect {log}')
                    except BaseException:
                        for process in (z, q, p):
                            if process is not None and process.poll() is None: process.kill(); process.wait()
                        raise
            destination = bams / (lib['sample'] + '.bam')
            merged = work / 'merged.bam'
            if len(lanes) == 1: shutil.copyfile(lanes[0], merged)
            else: run_command(prefix(tools, 'samtools') + ['merge', '-f', '-@', str(threads), str(merged), *map(str, lanes)], log, history)
            check_bam(merged, ids, lengths)
            merged.replace(destination)
            run_command(prefix(tools, 'samtools') + ['index', str(destination)], log, history)
        result = dict(context=context, finished_utc=now(), bam_files={lib['sample'] + '.bam': sha(bams / (lib['sample'] + '.bam')) for lib in libraries},
                      note='One BAM per library; disjoint unmerged pairs, merged fragments and passing orphans combined. BAMs share the exact prepared reference. Read identity uses paths/sizes/mtimes, not full FASTQ hashes.')
        verify_bams(output, result)
        atomic_json(manifest, result)
        return result
    finally:
        shutil.rmtree(work)


def method_commands(output, method, tools, threads, device, seed, minimum_bin):
    raw = output / method / 'raw'
    reference, bams = output / 'contigs.fasta', output / 'bams'
    prepared = load_inputs(output)
    minimum = prepared['context']['min_contig_length']
    if method == 'metabat2':
        depth = output / method / 'depth.tsv'
        return [prefix(tools, 'jgi_summarize_bam_contig_depths') + ['--outputDepth', str(depth), *[str(bams / n) for n in sorted(json.loads((output / 'mapping.json').read_text())['bam_files'])]],
                prefix(tools, 'metabat2') + ['-i', str(reference), '-a', str(depth), '-o', str(raw / 'bin'), '-m', str(minimum), '-s', str(minimum_bin), '-t', str(threads), '--seed', str(seed)]]
    if method == 'taxvamb':
        return [prefix(tools, 'vamb') + ['bin', 'taxvamb', '--outdir', str(raw), '--fasta', str(reference), '--bamdir', str(bams),
                                       '--taxonomy', str(output / 'taxonomy.tsv'), '--minfasta', str(minimum_bin), '-m', str(minimum), '-p', str(threads), '--seed', str(seed), '-o', *(['--cuda'] if device == 'cuda' else [])]]
    batch = min(1024, max(2, prepared['selected_contigs'] // 2))
    return [prefix(tools, 'comebin') + ['-a', str(reference), '-o', str(raw), '-p', str(bams), '-t', str(threads), '-d', device, '-s', str(seed), '-b', str(batch)]]


def normalize(output, method, minimum_bin):
    directory = output / method
    raw = directory / 'raw'
    folder = raw / 'comebin_res/comebin_res_bins' if method == 'comebin' else raw / 'bins' if method == 'taxvamb' else raw
    if not folder.is_dir(): raise ValueError('Binner did not produce its documented bin directory: ' + str(folder))
    selected = dict(fasta(output / 'contigs.fasta'))
    metadata = {r['contig']: r for r in read_table(output / 'contigs.tsv', ['contig', 'genus'])}
    assignments, summaries = {}, []
    bins = directory / 'bins'; bins.mkdir(exist_ok=True)
    raw_files = sorted(p for p in folder.iterdir() if p.is_file() and p.suffix.lower() in ('.fa', '.fna', '.fasta'))
    for i, path in enumerate(raw_files, 1):
        within(path, output)
        records = list(fasta(path)); bin_id = method + '_' + f'{i:05d}'
        if not records: raise ValueError('Binner produced an empty bin FASTA: ' + str(path))
        for cid, seq in records:
            if cid not in selected or selected[cid].upper() != seq.upper(): raise ValueError('Binner FASTA does not match prepared input: ' + cid)
            if cid in assignments: raise ValueError('Overlapping candidate bins: ' + cid)
            assignments[cid] = bin_id
        total = sum(len(seq) for _, seq in records)
        exported = total >= minimum_bin
        if exported:
            with (bins / (bin_id + '.fasta')).open('w') as target:
                for cid, seq in records: target.write('>' + cid + '\n' + seq + '\n')
        genera = Counter(metadata[cid]['genus'] for cid, _ in records if metadata[cid]['genus'] not in UNKNOWN)
        summaries.append(dict(bin=bin_id, native_bin=path.name, exported=exported, contigs=len(records), total_length_bp=total,
                              GC_percent=100 * sum(seq.upper().count('G') + seq.upper().count('C') for _, seq in records) / total,
                              named_genera=';'.join(sorted(genera)), multiple_named_genera=len(genera) > 1,
                              completeness_percent='', contamination_percent=''))
    table(directory / 'summary.tsv', summaries, ['bin', 'native_bin', 'exported', 'contigs', 'total_length_bp', 'GC_percent', 'named_genera', 'multiple_named_genera', 'completeness_percent', 'contamination_percent'])
    table(directory / 'membership.tsv', [dict(contig=cid, bin=assignments.get(cid, ''), assigned=cid in assignments) for cid in selected], ['contig', 'bin', 'assigned'])
    with (directory / 'unbinned.fasta').open('w') as handle:
        for cid, seq in selected.items():
            if cid not in assignments: handle.write('>' + cid + '\n' + seq + '\n')
    return dict(bins=len(summaries), exported_bins=sum(r['exported'] for r in summaries), unbinned_contigs=len(selected) - len(assignments))


def package(output):
    prepared = load_inputs(output)
    names = ['input_manifest.json', *prepared['files'], 'mapping.json', 'commands.jsonl', 'mapping.log']
    for method in METHODS:
        directory = output / method
        status = directory / 'result.json'
        if not status.is_file(): continue
        data = json.loads(status.read_text())
        names += [method + '/result.json', method + '/run.log']
        if data.get('status') != 'completed': continue
        for name, checksum in data['files'].items():
            if sha(within(output / name, output)) != checksum: raise ValueError('Candidate output changed: ' + name)
            names.append(name)
    target = output / 'alternative_binning.zip'
    with tempfile.NamedTemporaryFile(dir=output, suffix='.zip', delete=False) as handle: temp = Path(handle.name)
    try:
        with zipfile.ZipFile(temp, 'w', zipfile.ZIP_DEFLATED, compresslevel=3, allowZip64=True) as archive:
            archive.writestr('README.txt', 'MetaHopper alternative candidate bins\n\nIndependent bin versions; canonical MetaHopper results are unchanged.\nInspect each method summary.tsv, membership.tsv and bins/*.fasta.\nUnbinned means absent from native emitted bin FASTAs, including clusters suppressed by native size cutoffs; inspect native_membership.tsv when present.\nSmall native bins may not be exported; see exported in summary.tsv.\nMixed saved genus labels are a review flag, not a measured contamination score.\nCompleteness/contamination are unassessed until quality tools are run.\nNo reads, BAMs, model weights or training arrays are included.\n')
            for name in dict.fromkeys(names):
                path = within(output / name, output)
                if path.is_file(): archive.write(path, name)
        temp.replace(target)
    finally: temp.unlink(missing_ok=True)
    print('Portable candidate bins: ' + str(target), flush=True)


def execute_method(output, method, tools, threads, device, seed, minimum_bin, dry_run=False, export_package=True):
    prepared = load_inputs(output)
    mapping = json.loads((output / 'mapping.json').read_text())
    verify_bams(output, mapping)
    identities = check_method(tools, method)
    if method == 'taxvamb' and not any(r['predictions'] for r in read_table(output / 'taxonomy.tsv', ['predictions'])):
        raise ValueError('TaxVAMB needs saved taxonomy labels; use MetaBAT2/COMEbin for an entirely unclassified catalogue')
    commands = method_commands(output, method, tools, threads, device, seed, minimum_bin)
    if dry_run:
        for cmd in commands: print(shlex.join(cmd))
        return
    directory = output / method; directory.mkdir(exist_ok=True)
    record_path = directory / 'result.json'
    context = dict(input_files=prepared['files'], bam_files=mapping['bam_files'], tools=identities,
                   device=device, seed=seed, min_bin_size=minimum_bin, commands=commands)
    if record_path.is_file():
        previous = json.loads(record_path.read_text())
        if previous.get('context') == context and previous.get('status') == 'completed':
            for name, checksum in previous['files'].items():
                if sha(within(output / name, output)) != checksum: raise ValueError('Candidate output changed: ' + name)
            print('Reuse candidate bins: ' + method)
            if export_package: package(output)
            return
        raise ValueError('Existing/failed method output retained; use a new -o directory for a new attempt')
    raw = directory / 'raw'
    if raw.exists(): raise ValueError('Untracked native output exists; use a new output directory')
    if method == 'metabat2': raw.mkdir()
    record = dict(status='running', started_utc=now(), context=context, method=method)
    atomic_json(record_path, record)
    try:
        for cmd in commands: run_command(cmd, directory / 'run.log', output / 'commands.jsonl')
        load_inputs(output)
        verify_bams(output, mapping)
        counts = normalize(output, method, minimum_bin)
        files = [directory / 'summary.tsv', directory / 'membership.tsv', directory / 'unbinned.fasta', *sorted((directory / 'bins').glob('*.fasta'))]
        native_table = (raw / 'vaevae_clusters_unsplit.tsv' if method == 'taxvamb' else
                        raw / 'comebin_res/comebin_res.tsv' if method == 'comebin' else None)
        if native_table is not None and native_table.is_file():
            shutil.copyfile(within(native_table, output), directory / 'native_membership.tsv')
            files.append(directory / 'native_membership.tsv')
        record.update(status='completed', finished_utc=now(), counts=counts,
                      files={str(p.relative_to(output)): sha(p) for p in files})
        atomic_json(record_path, record)
    except BaseException as exc:
        record.update(status='failed', error=str(exc), finished_utc=now()); atomic_json(record_path, record); raise
    if export_package: package(output)


def run_pipeline_methods(root, config, methods, threads=16, device='cpu', force=False):
    """Called under the main run lock, after core completion, before portable export.

    Keep the current results at RUN/binning; archive incompatible/failed versions
    rather than deleting them. Compatible mappings and completed methods reuse
    the same verified manifests as the individual operations above.
    """
    root = Path(root).resolve(); completed_run(root)
    output = root / 'binning'; tools = config.get('tools', {})
    def archive(path):
        target = path.with_name(path.name + '.previous-' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ'))
        path.rename(target)
        print('Previous binning version retained: ' + str(target), flush=True)
    if force and output.exists(): archive(output)
    if output.exists():
        try:
            prepare(root, output)
            if (output / 'mapping.json').exists():
                _, wanted = mapping_inputs(output, tools, [])
                old = json.loads((output / 'mapping.json').read_text())
                if old.get('context') != wanted: raise ValueError('Mapping inputs changed')
                verify_bams(output, old)
        except (OSError, ValueError, KeyError, TypeError):
            archive(output)
    output.mkdir(exist_ok=True)
    prepare(root, output)
    mapping = map_reads(output, tools, [], threads)
    for method in methods:
        directory = output / method
        if directory.exists():
            reuse = False
            try:
                previous = json.loads((directory / 'result.json').read_text())
                wanted = dict(input_files=load_inputs(output)['files'], bam_files=mapping['bam_files'],
                              tools=check_method(tools, method), device=device, seed=42, min_bin_size=50000,
                              commands=method_commands(output, method, tools, threads, device, 42, 50000))
                reuse = previous.get('status') == 'completed' and previous.get('context') == wanted
                if reuse:
                    reuse = all(sha(within(output / name, output)) == checksum for name, checksum in previous['files'].items())
            except (OSError, ValueError, KeyError, TypeError):
                pass
            if not reuse: archive(directory)
        execute_method(output, method, tools, threads, device, 42, 50000, export_package=False)
    record = dict(status='completed', methods=methods, finished_utc=now(),
                  input_manifest='binning/input_manifest.json',
                  results={m: json.loads((output / m / 'result.json').read_text())['counts'] for m in methods})
    atomic_json(output / 'binning_manifest.json', record)
    return output / 'binning_manifest.json'


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=['prepare', 'map', 'run', 'check', 'package'])
    p.add_argument('-i', '--input', type=Path, help='Completed MetaHopper run (prepare/run)')
    p.add_argument('-o', '--output', type=Path, help='Separate candidate workspace; default RUN/alternative_binning')
    p.add_argument('-c', '--config', type=Path, help='Site JSON; optional tools.metabat2, tools.vamb, tools.comebin executable prefixes')
    p.add_argument('--method', choices=METHODS, default='metabat2')
    p.add_argument('--read-run', action='append', type=Path, help='Retained-read library to map to THIS assembly; repeat for co-abundance')
    p.add_argument('-t', '--threads', type=int, default=16)
    p.add_argument('--min-contig-length', type=int, default=2500)
    p.add_argument('--min-bin-size', type=int, default=50000)
    p.add_argument('--include-unclassified', action='store_true', help='Also include unclassified contigs positively predicted prokaryotic by Tiara')
    p.add_argument('--device', choices=['cpu', 'cuda'], default='cpu')
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--dry-run', action='store_true', help='Run action only: print binner commands using existing prepared/mapped inputs')
    a = p.parse_args(argv)
    if a.threads < 1 or a.min_contig_length < 1500 or a.min_bin_size < 10000 or a.seed < 1:
        p.error('Require threads >=1, min-contig-length >=1500, min-bin-size >=10000, seed >=1')
    tools = config_tools(a.config)
    if a.action == 'check':
        print(json.dumps(check_method(tools, a.method), indent=2)); return 0
    if a.action in ('prepare', 'run') and a.input is None: p.error('prepare/run requires -i RUN')
    output = (a.output or (a.input / 'alternative_binning' if a.input else None))
    if output is None: p.error('map/package requires -o pointing to a prepared workspace')
    output = output.resolve()
    if a.input and (output == a.input.resolve() or a.input.resolve().is_relative_to(output)):
        p.error('Use a separate candidate workspace, not the run directory or its ancestor')
    with locked(output):
        if a.dry_run:
            if a.action != 'run': p.error('--dry-run is only valid with run')
            load_inputs(output)
            execute_method(output, a.method, tools, a.threads, a.device, a.seed, a.min_bin_size, True)
            return 0
        if a.action in ('prepare', 'run'): prepare(a.input, output, a.min_contig_length, a.include_unclassified)
        if a.action in ('map', 'run'):
            # Check the binner BEFORE any new expensive mapping.
            if a.action == 'run': check_method(tools, a.method)
            map_reads(output, tools, a.read_run, a.threads)
        if a.action == 'run': execute_method(output, a.method, tools, a.threads, a.device, a.seed, a.min_bin_size)
        if a.action == 'package': package(output)
    return 0


if __name__ == '__main__':
    try: raise SystemExit(main())
    except (OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as exc:
        raise SystemExit('ERROR: ' + str(exc))
