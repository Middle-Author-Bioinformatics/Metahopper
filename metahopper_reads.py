"""Disjoint paired and single read streams, shared by assembly and mapping."""
from dataclasses import dataclass
from collections.abc import Sequence
import gzip
import itertools
import json
from pathlib import Path


@dataclass(frozen=True)
class ReadSet(Sequence):
    paired: tuple = ()
    singles: tuple = ()

    def __post_init__(self):
        if len(self.paired) not in (0, 2):
            raise ValueError('A read set needs zero or two paired files')

    def __iter__(self):
        return iter(self.paired + self.singles)

    def __len__(self):
        return len(self.paired) + len(self.singles)

    def __getitem__(self, item):
        return (self.paired + self.singles)[item]

    @property
    def lanes(self):
        return ([self.paired] if self.paired else []) + [(p,) for p in self.singles]


def read_set(reads):
    if isinstance(reads, ReadSet):
        return reads
    reads = tuple(reads)
    return ReadSet(paired=reads) if len(reads) == 2 else ReadSet(singles=reads)


def fastq(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        while True:
            head = handle.readline()
            if not head:
                break
            seq, plus, qual = handle.readline().rstrip('\r\n'), handle.readline(), handle.readline().rstrip('\r\n')
            if not head.startswith('@') or not plus.startswith('+') or not seq or len(seq) != len(qual):
                raise ValueError('Invalid/truncated FASTQ in ' + str(path))
            yield head.rstrip('\r\n'), seq, qual


def qc_paths(out, paired):
    root = Path(out) / 'qc'
    names = ['qc.R1.fq.gz', 'fastp.json', 'fastp.html', 'read_manifest.json']
    if paired:
        names += ['qc.R2.fq.gz', 'qc.single.fq.gz', 'qc.merged.fq.gz',
                  'qc.orphan.R1.fq.gz', 'qc.orphan.R2.fq.gz']
    return [root / name for name in names]


def finish_qc(out, paired):
    """Count/validate retained streams and combine singles without duplicating pairs."""
    root = Path(out) / 'qc'
    counts, bases = {}, {}
    names = ['qc.R1.fq.gz'] + (['qc.R2.fq.gz', 'qc.merged.fq.gz', 'qc.orphan.R1.fq.gz', 'qc.orphan.R2.fq.gz'] if paired else [])
    for name in names:
        path = root / name
        # fastp can leave optional outputs absent when there are no such records.
        if not path.exists() and name not in ('qc.R1.fq.gz', 'qc.R2.fq.gz'):
            with gzip.open(path, 'wt'):
                pass
        counts[name], bases[name] = 0, 0
    def observe(name, record):
        counts[name] += 1; bases[name] += len(record[1])
    if paired:
        for pair in itertools.zip_longest(fastq(root / 'qc.R1.fq.gz'), fastq(root / 'qc.R2.fq.gz')):
            if any(record is None for record in pair): raise ValueError('fastp produced unequal paired read counts')
            labels = [record[0][1:].split()[0] for record in pair]
            labels = [value[:-2] if value.endswith(('/1', '/2')) else value for value in labels]
            if labels[0] != labels[1]: raise ValueError('fastp paired read identifiers are not synchronized')
            for name, record in zip(('qc.R1.fq.gz', 'qc.R2.fq.gz'), pair): observe(name, record)
    else:
        for record in fastq(root / 'qc.R1.fq.gz'): observe('qc.R1.fq.gz', record)
    if paired:
        with gzip.open(root / 'qc.single.fq.gz', 'wt', compresslevel=3) as target:
            for name in ('qc.merged.fq.gz', 'qc.orphan.R1.fq.gz', 'qc.orphan.R2.fq.gz'):
                for head, seq, qual in fastq(root / name):
                    observe(name, (head, seq, qual))
                    target.write(f'{head}\n{seq}\n+\n{qual}\n')
    singles = sum(counts.get(name, 0) for name in names if name.startswith(('qc.merged', 'qc.orphan')))
    manifest = dict(schema='metahopper-reads-2', paired_input=paired, counts=counts, bases=bases,
                    unmerged_pairs=counts['qc.R1.fq.gz'] if paired else 0,
                    merged_fragments=counts.get('qc.merged.fq.gz', 0),
                    orphan_reads=counts.get('qc.orphan.R1.fq.gz', 0) + counts.get('qc.orphan.R2.fq.gz', 0),
                    single_reads=singles if paired else counts['qc.R1.fq.gz'],
                    note='Merged fragments replace both input mates; unmerged pairs and passing orphans are disjoint.')
    manifest['retained_input_reads'] = (2 * manifest['unmerged_pairs'] + 2 * manifest['merged_fragments'] + manifest['orphan_reads']
                                        if paired else manifest['single_reads'])
    if not manifest['retained_input_reads']:
        raise ValueError('No reads passed QC')
    (root / 'read_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return load_qc(out)


def load_qc(out):
    root = Path(out) / 'qc'
    data = json.loads((root / 'read_manifest.json').read_text())
    if data.get('schema') != 'metahopper-reads-2':
        raise ValueError('Incompatible QC read manifest; regenerate QC')
    if data['paired_input']:
        return ReadSet(paired=(root / 'qc.R1.fq.gz', root / 'qc.R2.fq.gz') if data['unmerged_pairs'] else (),
                       singles=(root / 'qc.single.fq.gz',) if data['single_reads'] else ())
    return ReadSet(singles=(root / 'qc.R1.fq.gz',))
