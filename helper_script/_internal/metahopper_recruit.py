"""Opt-in, bounded end-seeded exact-k-mer read recruitment; never assigns contigs."""
from collections import Counter
import gzip
import itertools
import sqlite3
import tempfile
import time
from pathlib import Path

from helper_script._internal.metahopper_reads import fastq, read_set
from helper_script._internal.metahopper_state import atomic_json


def template_id(header):
    value = header.lstrip('@').split()[0]
    return value[:-2] if value.endswith(('/1', '/2')) else value


def kmers(sequence, k=31, deadline=None):
    sequence = sequence.upper()
    complement = str.maketrans('ACGT', 'TGCA')
    reverse = sequence.translate(complement)[::-1]
    for i in range(len(sequence) - k + 1):
        if deadline is not None and i % 8192 == 0 and time.monotonic() >= deadline:
            raise TimeoutError('Bounded recruitment time budget reached')
        word = sequence[i:i+k]
        if 3 <= len(set(word)) <= 4 and set(word) <= {'A', 'C', 'G', 'T'}:
            yield min(word, reverse[len(sequence)-i-k:len(sequence)-i])


def bounded_walk(reads, pool, eligible, seqs, requested, audit_path, rounds=1,
                 max_extra_fraction=.25, timeout=120, max_bin_bp=5_000_000, max_kmers=500_000):
    """One or two short extensions of explicitly named, small, classified seed bins.

    Only passing QC fragments are scanned. The entire original assembly is a
    competitor: anchor words occurring outside their seed bin are removed each
    round. Templates already recruited to any bin cannot be recruited again.
    Added bases are capped against the ORIGINAL competitive pool, not each round.
    Candidate assemblies still pass the ordinary retention/inflation gates.
    """
    if not 1 <= rounds <= 2 or not 0 < max_extra_fraction <= .25 or not 0 < timeout <= 1800:
        raise ValueError('Bounded walk requires 1–2 rounds, at most 25% extra bases, and a 1–1800 second budget')
    requested = list(dict.fromkeys(requested))
    if len(requested) > 3:
        raise ValueError('Bounded walk supports at most three explicitly named bins')
    selected = {}
    result = dict(schema='metahopper-bounded-walk-1', k=31, min_distinct_matches=3, requested_rounds=rounds,
                  max_extra_fraction=max_extra_fraction, bins={}, elapsed_seconds=0, status='completed',
                  note='Experimental exact-k-mer end recruitment, not genome completion or a taxonomic assignment. Ordinary reassembly gates still apply.')
    for name in requested:
        entry = eligible.get(name)
        if not entry or entry.get('skip') or name.lower().startswith('unclassified'):
            raise ValueError('Bounded walk requires an eligible named bin: ' + name)
        if entry['bp'] > max_bin_bp:
            raise ValueError(f'Bounded walk bin {name} exceeds the {max_bin_bp:,} bp seed limit')
        baseline = pool.bases.get(name, 0)
        if not baseline:
            raise ValueError('Bounded walk requires an existing competitive read pool: ' + name)
        selected[name] = set(entry['members'])
        result['bins'][name] = dict(seed_reads=pool.counts[name], seed_bases=baseline,
                                   seed_templates=sum(v for suffix,v in pool.suffix_counts[name].items() if suffix != 'R2'),
                                   added_templates=0, added_bases=0, rounds=0, stop_reason='no_new_reads')
    started = time.monotonic()
    deadline = started + timeout
    owners = {}
    for name, members in selected.items():
        for cid in members:
            for sequence in (seqs[cid][:500], seqs[cid][-500:]):
                for word in kmers(sequence):
                    if word in owners and owners[word] != name: owners[word] = None
                    else: owners.setdefault(word, name)
                    if len(owners) > max_kmers:
                        raise ValueError('Bounded walk seed exceeds the anchor-memory cap; use a smaller bin')
    pool.close()
    pool.writers.touched.update(pool.directory.glob('*.fq.gz'))
    temporary = tempfile.NamedTemporaryFile(prefix='mh-walk-', suffix='.sqlite', dir=pool.directory, delete=False)
    temporary.close()
    connection = sqlite3.connect(temporary.name)
    connection.execute('CREATE TABLE seen (id TEXT PRIMARY KEY) WITHOUT ROWID')
    try:
        # Disk-backed template deduplication avoids an unbounded Python read-name set.
        def roster(path):
            for head, _, _ in fastq(path):
                if time.monotonic() >= deadline: raise TimeoutError('Bounded recruitment time budget reached')
                yield (template_id(head),)
        for path in pool.directory.glob('*.fq.gz'):
            connection.executemany('INSERT OR IGNORE INTO seen VALUES (?)', roster(path))
        connection.commit()
        for round_index in range(rounds):
            if len(owners) > max_kmers:
                result['status'] = 'bounded_stop'; break
            # Remove repetitive anchors and exact matches in any competing contig.
            for cid, sequence in seqs.items():
                for word in kmers(sequence, deadline=deadline):
                    name = owners.get(word)
                    if name is not None and cid not in selected[name]: owners[word] = None
                if time.monotonic() >= deadline:
                    result['status'] = 'timeout'; break
            if result['status'] == 'timeout': break
            anchors = {word: name for word, name in owners.items() if name is not None}
            if not anchors: break
            novel = {}
            accepted_round = Counter()
            for lane in read_set(reads).lanes:
                streams = [fastq(path) for path in lane]
                for records in itertools.zip_longest(*streams):
                    if any(record is None for record in records): raise ValueError('Unsynchronized QC mates during bounded recruitment')
                    identifiers = {template_id(record[0]) for record in records}
                    if len(identifiers) != 1: raise ValueError('QC mate identifiers do not match')
                    identity = next(iter(identifiers))
                    if time.monotonic() >= deadline:
                        result['status'] = 'timeout'; break
                    if connection.execute('SELECT 1 FROM seen WHERE id=?', (identity,)).fetchone(): continue
                    words = {word for _, sequence, _ in records for word in kmers(sequence, deadline=deadline)}
                    hits = Counter(anchors[word] for word in words if word in anchors)
                    if len(hits) != 1: continue
                    name, support = next(iter(hits.items()))
                    if support < 3: continue
                    record = result['bins'][name]
                    added = sum(len(item[1]) for item in records)
                    if record['added_bases'] + added > min(10_000_000, int(record['seed_bases'] * max_extra_fraction)):
                        record['stop_reason'] = 'original_pool_growth_cap'; continue
                    if round_index + 1 < rounds and len(owners) + len(novel) + sum(word not in owners and word not in novel for word in words) > max_kmers:
                        result['status'] = 'bounded_stop'; break
                    connection.execute('INSERT INTO seen VALUES (?)', (identity,))
                    for i, (head, sequence, quality) in enumerate(records):
                        suffix = ('R1' if i == 0 else 'R2') if len(lane) == 2 else 'SE'
                        pool.writers.write(pool.directory / f'{name}.{suffix}.fq.gz', f'{head}\n{sequence}\n+\n{quality}\n')
                        pool.counts[name] += 1; pool.bases[name] += len(sequence); pool.suffix_counts[name][suffix] += 1
                    if round_index + 1 < rounds:
                        for word in words.difference(owners):
                            if word in novel and novel[word] != name: novel[word] = None
                            else: novel.setdefault(word, name)
                    record['added_templates'] += 1; record['added_bases'] += added
                    record['rounds'] = round_index + 1; record['stop_reason'] = 'round_limit'
                    accepted_round[name] += 1
                    if len(novel) + len(owners) > max_kmers:
                        result['status'] = 'bounded_stop'; break
                if result['status'] != 'completed': break
            connection.commit(); pool.close()
            if result['status'] != 'completed' or not accepted_round: break
            owners.update(novel)
        if result['status'] != 'completed':
            for record in result['bins'].values(): record['stop_reason'] = result['status']
    except TimeoutError:
        result['status'] = 'timeout'
        for record in result['bins'].values(): record['stop_reason'] = 'timeout'
    finally:
        pool.close(); connection.close(); Path(temporary.name).unlink(missing_ok=True)
        result['elapsed_seconds'] = round(time.monotonic() - started, 3)
        atomic_json(audit_path, result)
    return result
