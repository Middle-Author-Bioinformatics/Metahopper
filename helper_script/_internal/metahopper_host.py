"""Optional reference-specific host depletion of disjoint post-QC read streams."""
from collections import Counter
from contextlib import ExitStack
import fcntl
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import tempfile

from helper_script._internal.metahopper_reads import ReadSet, read_set
from helper_script._internal.metahopper_run_info import file_sha256
from helper_script._internal.metahopper_state import atomic_json, fingerprint


INDEX_PARTS = ('1', '2', '3', '4', 'rev.1', 'rev.2')


def index_files(prefix):
    for extension in ('bt2', 'bt2l'):
        paths = [Path(str(prefix) + '.' + part + '.' + extension) for part in INDEX_PARTS]
        if all(path.is_file() and path.stat().st_size > 0 for path in paths): return paths
    return []


def host_index(runner, host, cache, threads):
    """A content/tool-keyed cache; concurrent samples never use a partial index."""
    host = Path(host).resolve()
    before = fingerprint(host)
    source_sha = file_sha256(host)
    if fingerprint(host) != before: raise RuntimeError('Host FASTA changed while hashing; use a stable reference')
    builder = runner.command('bowtie2-build', [])
    key = dict(schema='metahopper-host-index-1', source_sha256=source_sha,
               builder=builder, launcher=fingerprint(shutil.which(builder[0])))
    identity = hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()
    cache = Path(cache).expanduser().resolve(); cache.mkdir(parents=True, exist_ok=True)
    destination = cache / identity; prefix = destination / 'host'
    with (cache / (identity + '.lock')).open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            record = json.loads((destination / 'index.json').read_text())
            paths = index_files(prefix)
            if record.get('key') == key and paths and record.get('files') == [fingerprint(path) for path in paths]:
                return prefix, dict(reference=str(host), source_sha256=source_sha, index_reused=True)
        except (OSError, ValueError, TypeError):
            pass
        with tempfile.TemporaryDirectory(prefix='.host-build-', dir=cache) as directory:
            temporary = Path(directory)
            reference = host
            if str(host).endswith('.gz'):
                reference = temporary / 'reference.fasta'
                with gzip.open(host, 'rb') as source, reference.open('wb') as target:
                    shutil.copyfileobj(source, target, 4 * 1024 * 1024)
            runner.run('bowtie2-build', ['--threads', threads, reference, temporary / 'host'], 'host_index')
            if not index_files(temporary / 'host'): raise RuntimeError('Host index build did not produce all six index files')
            if fingerprint(host) != before: raise RuntimeError('Host FASTA changed during indexing; retry with a stable reference')
            if reference != host: reference.unlink()
            if destination.exists(): shutil.rmtree(destination)
            temporary.rename(destination)
            atomic_json(destination / 'index.json', dict(key=key, files=[fingerprint(path) for path in index_files(prefix)]))
    return prefix, dict(reference=str(host), source_sha256=source_sha, index_reused=False)


def host_outputs(out):
    root = Path(out) / 'host_filter'
    return [root / name for name in ('retained.R1.fq.gz', 'retained.R2.fq.gz', 'retained.single.fq.gz', 'summary.json')]


def load_host_reads(out):
    outputs = host_outputs(out)
    summary = json.loads(outputs[-1].read_text())
    if summary.get('schema') != 'metahopper-host-filter-1': raise ValueError('Incompatible host-filter summary')
    counts = summary['counts']
    return ReadSet(paired=tuple(outputs[:2]) if counts.get('retained_pairs') else (),
                   singles=(outputs[2],) if counts.get('retained_singles') else ())


def template_id(record):
    name = record.query_name
    return name[:-2] if name.endswith(('/1', '/2')) else name


def write_record(handle, record):
    import pysam
    sequence, qualities = record.get_forward_sequence(), record.get_forward_qualities()
    if sequence is None or qualities is None: raise ValueError('Host alignment lacks retained-read sequence/quality')
    handle.write('@' + record.query_name + '\n' + sequence + '\n+\n' + pysam.qualities_to_qualitystring(qualities) + '\n')


def route_host(records, paired, writers, counts, keep_orphans=False):
    """Do not equate 'not concordant' with host-free, and do not require high MAPQ."""
    primary = [r for r in records if not r.is_secondary and not r.is_supplementary]
    counts['input_reads'] += len(primary)
    if paired:
        if len(primary) != 2: raise ValueError('Expected two primary host-alignment records per template; check FASTQ identifiers')
        left = next((r for r in primary if r.is_read1), None)
        right = next((r for r in primary if r.is_read2), None)
        if left is None or right is None or left is right or any(r.is_read1 == r.is_read2 for r in primary):
            raise ValueError('Invalid mate flags in host alignments')
        counts['input_pairs'] += 1
        mapped = [any(not r.is_unmapped and (r.is_read1 if i == 0 else r.is_read2) for r in records) for i in (0, 1)]
        counts['host_aligned_reads'] += sum(mapped)
        if not any(mapped):
            write_record(writers['R1'], left); write_record(writers['R2'], right)
            counts['retained_pairs'] += 1; counts['retained_reads'] += 2
        else:
            counts['host_positive_pairs'] += 1
            for record, aligned in zip((left, right), mapped):
                if not aligned and keep_orphans:
                    write_record(writers['SE'], record)
                    counts['rescued_orphans'] += 1; counts['retained_singles'] += 1; counts['retained_reads'] += 1
                elif not aligned:
                    counts['unmapped_partners_discarded'] += 1
    else:
        if len(primary) != 1: raise ValueError('Expected one primary host-alignment record per single read')
        counts['input_singles'] += 1
        if any(not r.is_unmapped for r in records): counts['host_aligned_reads'] += 1
        else:
            write_record(writers['SE'], primary[0]); counts['retained_singles'] += 1; counts['retained_reads'] += 1


def filter_host(runner, host, reads, out, threads, cache, keep_orphans=False):
    import pysam
    out = Path(out); directory = out / 'host_filter'; directory.mkdir(parents=True, exist_ok=True)
    prefix, reference = host_index(runner, host, cache, threads)
    counts = Counter({name:0 for name in ('input_reads', 'input_pairs', 'input_singles', 'host_aligned_reads',
                                         'host_positive_pairs', 'retained_pairs', 'retained_singles',
                                         'rescued_orphans', 'unmapped_partners_discarded', 'retained_reads', 'removed_reads')})
    with tempfile.TemporaryDirectory(prefix='.filter-', dir=directory) as folder, ExitStack() as stack:
        temporary = Path(folder)
        writers = {suffix: stack.enter_context(gzip.open(temporary / name, 'wt', compresslevel=3)) for suffix, name in
                   [('R1', 'retained.R1.fq.gz'), ('R2', 'retained.R2.fq.gz'), ('SE', 'retained.single.fq.gz')]}
        for i, lane in enumerate(read_set(reads).lanes):
            arguments = ['--end-to-end', '--very-sensitive', '--reorder', '-p', threads, '-x', prefix]
            arguments += ['-1', lane[0], '-2', lane[1]] if len(lane) == 2 else ['-U', lane[0]]
            command = runner.command('bowtie2', arguments); runner.record(command)
            with (runner.logdir / f'host_filter_lane{i+1}.log').open('wb') as log:
                process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log, env=runner.env, start_new_session=True)
                try:
                    with pysam.AlignmentFile(process.stdout, 'r', check_sq=True) as alignments:
                        for _, group in itertools.groupby(alignments, template_id):
                            route_host(list(group), len(lane) == 2, writers, counts, keep_orphans)
                    code = process.wait()
                    if code: raise RuntimeError(f'Host Bowtie2 alignment failed ({code}); see {log.name}')
                except BaseException:
                    try: os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError: pass
                    process.wait(); raise
                finally:
                    process.stdout.close()
        stack.close()
        counts['removed_reads'] = counts['input_reads'] - counts['retained_reads']
        summary = dict(schema='metahopper-host-filter-1', reference=reference, counts=dict(counts),
                       pair_policy='rescue_unmapped_mate' if keep_orphans else 'remove_pair_if_either_mate_aligns',
                       removed_fraction=counts['removed_reads'] / max(1, counts['input_reads']),
                       note='Counts are post-QC read records (a merged fragment is one record). Retained means not aligned to this host reference, not proven microbial.')
        for name in ('retained.R1.fq.gz', 'retained.R2.fq.gz', 'retained.single.fq.gz'):
            os.replace(temporary / name, directory / name)
        atomic_json(directory / 'summary.json', summary)
    if not counts['retained_reads']: raise ValueError('No reads remain after host subtraction; inspect host_filter/summary.json and the host reference')
    return load_host_reads(out)
