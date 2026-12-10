"""Host removal must retain disjoint streams and never confuse discordance with absence."""
import argparse
from collections import Counter
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import pysam

import MetaHopper as pipeline
from depracated import run_metahopper_batch as batch
from metahopper_host import INDEX_PARTS, filter_host, host_index, host_outputs, route_host
from metahopper_reads import ReadSet, fastq
from metahopper_state import Checkpoints


HEADER = pysam.AlignmentHeader.from_references(['host'], [1000])


def record(name, flag):
    mapped = not flag & 4
    return pysam.AlignedSegment.fromstring(
        f'{name}\t{flag}\t' + ('host\t1\t0\t8M' if mapped else '*\t0\t0\t*') +
        '\t*\t0\t0\tACGTACGA\tIIIIIIII', HEADER)


class FakeRunner:
    def __init__(self, root, sam=None):
        self.logdir = root / 'logs'; self.logdir.mkdir(exist_ok=True)
        self.env = None; self.builds = 0; self.commands = []
        self.sam = sam or {}
        self.stub = root / 'aligner.py'
        self.stub.write_text('import sys\np=sys.argv[1:]\nprint(' + repr('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:host\tLN:1000') + ')\n' +
                             'print(' + repr(self.sam) + '.get("paired" if "-1" in p else "single", ""),end="")\n')

    def command(self, name, args):
        if name == 'bowtie2': return [sys.executable, str(self.stub), *map(str, args)]
        return ['test-bowtie2-build', *map(str, args)]

    def record(self, command): self.commands.append(command)

    def run(self, name, args, label):
        self.builds += 1
        self.reference = Path(args[-2]).read_text()
        for part in INDEX_PARTS: Path(str(args[-1]) + '.' + part + '.bt2').write_text('index')


class HostFilterTests(unittest.TestCase):
    def route(self, flags, paired=True, rescue=False):
        writers = {key: io.StringIO() for key in ('R1', 'R2', 'SE')}; counts = Counter()
        records = [record('template', flag) for flag in flags]
        route_host(records, paired, writers, counts, rescue)
        return counts, {key: value.getvalue() for key, value in writers.items()}

    def test_unmapped_pair_is_preserved_with_quality(self):
        counts, streams = self.route([77, 141])
        self.assertEqual(counts['retained_reads'], 2)
        self.assertEqual(counts['retained_pairs'], 1)
        self.assertEqual(streams['R1'], '@template\nACGTACGA\n+\nIIIIIIII\n')
        self.assertEqual(streams['R1'], streams['R2']); self.assertFalse(streams['SE'])

    def test_one_host_mate_default_removes_pair_and_opt_in_rescues_partner(self):
        counts, streams = self.route([73, 133])
        self.assertEqual(counts['host_aligned_reads'], 1)
        self.assertEqual(counts['unmapped_partners_discarded'], 1)
        self.assertFalse(any(streams.values()))
        counts, streams = self.route([73, 133], rescue=True)
        self.assertEqual(counts['rescued_orphans'], 1)
        self.assertEqual(counts['retained_singles'], 1)
        self.assertTrue(streams['SE']); self.assertFalse(streams['R1'] or streams['R2'])

    def test_discordant_mapq_zero_and_secondary_host_hits_are_not_host_free(self):
        counts, streams = self.route([65, 129])  # no proper-pair flag, MAPQ 0
        self.assertEqual(counts['host_aligned_reads'], 2); self.assertFalse(any(streams.values()))
        counts, streams = self.route([4, 256], paired=False)
        self.assertEqual(counts['host_aligned_reads'], 1); self.assertFalse(streams['SE'])

    def test_singles_preserve_forward_sequence_and_quality(self):
        counts, streams = self.route([20], paired=False)  # unmapped, reverse SAM sequence
        self.assertEqual(counts['retained_singles'], 1)
        self.assertIn('TCGTACGT', streams['SE'])
        with self.assertRaisesRegex(ValueError, 'two primary'): self.route([77])
        with self.assertRaisesRegex(ValueError, 'mate flags'): self.route([77, 77])

    def test_index_is_shared_by_content_and_incomplete_or_changed_indexes_rebuild(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); host = root / 'host.fa'; host.write_text('>host\nACGT\n')
            runner = FakeRunner(root)
            prefix, first = host_index(runner, host, root / 'cache', 2)
            same, second = host_index(runner, host, root / 'cache', 2)
            self.assertEqual(prefix, same); self.assertFalse(first['index_reused']); self.assertTrue(second['index_reused'])
            self.assertEqual(runner.builds, 1)
            Path(str(prefix) + '.1.bt2').unlink()
            host_index(runner, host, root / 'cache', 2); self.assertEqual(runner.builds, 2)
            Path(str(prefix) + '.2.bt2').write_text('corrupt index')
            host_index(runner, host, root / 'cache', 2); self.assertEqual(runner.builds, 3)
            host.write_text('>host\nACGTA\n')
            changed, _ = host_index(runner, host, root / 'cache', 2)
            self.assertNotEqual(prefix, changed); self.assertEqual(runner.builds, 4)

    def test_gzip_host_and_failed_partial_build(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); host = root / 'host.fa.gz'
            with gzip.open(host, 'wt') as stream: stream.write('>host\nACGT\n')
            runner = FakeRunner(root)
            with patch.object(runner, 'run'):
                with self.assertRaisesRegex(RuntimeError, 'six index'): host_index(runner, host, root / 'cache', 2)
            self.assertFalse(list((root / 'cache').glob('*/index.json')))
            prefix, _ = host_index(runner, host, root / 'cache', 2)
            self.assertEqual(runner.reference, '>host\nACGT\n')
            self.assertFalse((prefix.parent / 'reference.fasta').exists())

    def filter_fixture(self, root, rescue=False, all_host=False):
        host = root / 'host.fa'; host.write_text('>host\nACGT\n')
        sam = {'paired': '\n'.join(record(name, flag).to_string() for name, flag in
                   [('microbe', 77), ('microbe', 141), ('hostpair', 73), ('hostpair', 133)]) + '\n',
               'single': '\n'.join(record(name, flag).to_string() for name, flag in
                   [('merged', 4), ('hostsingle', 0)]) + '\n'}
        if all_host: sam = {'single': record('hostsingle', 0).to_string() + '\n'}
        runner = FakeRunner(root, sam)
        reads = ReadSet(singles=(root / 'single.fq.gz',)) if all_host else ReadSet(
            paired=(root / 'R1.fq.gz', root / 'R2.fq.gz'), singles=(root / 'single.fq.gz',))
        return runner, host, reads

    def test_streamed_filter_keeps_pair_and_merged_single_without_materializing_sam(self):
        for rescue in (False, True):
            with self.subTest(rescue=rescue), tempfile.TemporaryDirectory() as directory:
                root = Path(directory); runner, host, reads = self.filter_fixture(root)
                retained = filter_host(runner, host, reads, root, 2, root / 'cache', rescue)
                counts = json.loads(host_outputs(root)[-1].read_text())['counts']
                self.assertEqual(counts['input_reads'], 6)
                self.assertEqual(counts['retained_pairs'], 1)
                self.assertEqual(counts['retained_singles'], 1 + int(rescue))
                self.assertEqual(counts['removed_reads'], 3 - int(rescue))
                self.assertEqual([r[0] for r in fastq(retained.paired[0])], ['@microbe'])
                self.assertEqual(len(list(fastq(retained.singles[0]))), 1 + int(rescue))
                self.assertFalse(list(root.rglob('*.sam')) + list(root.rglob('*.bam')))
                self.assertIn('--reorder', runner.commands[0]); self.assertNotIn('--un-conc', runner.commands[0])

    def test_all_host_stops_with_counts_instead_of_assembling_empty_reads(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); runner, host, reads = self.filter_fixture(root, all_host=True)
            with self.assertRaisesRegex(ValueError, 'No reads remain'):
                filter_host(runner, host, reads, root, 2, root / 'cache')
            self.assertEqual(json.loads(host_outputs(root)[-1].read_text())['counts']['removed_reads'], 1)

    def test_stage_reuse_depends_on_host_policy_and_input_and_disabled_is_passthrough(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); runner, host, reads = self.filter_fixture(root)
            for path in reads: path.write_text('fixture')
            args = argparse.Namespace(host=host, host_keep_orphans=False, host_cache_dir=root / 'cache', threads=1)
            def state(): return Checkpoints(root, contexts={'host_filter': {'rescue': args.host_keep_orphans}}, log=lambda *_: None)
            with patch('metahopper_host.filter_host', wraps=filter_host) as filtering:
                pipeline.stage_host_filter(runner, args, root, reads, state())
                pipeline.stage_host_filter(runner, args, root, reads, state())
                self.assertEqual(filtering.call_count, 1)
                args.host_keep_orphans = True
                pipeline.stage_host_filter(runner, args, root, reads, state())
                self.assertEqual(filtering.call_count, 2)
                host.write_text('>host\nACGTA\n')
                pipeline.stage_host_filter(runner, args, root, reads, state())
                self.assertEqual(filtering.call_count, 3)
                args.host = None
                self.assertIs(pipeline.stage_host_filter(runner, args, root, reads, state()), reads)
                self.assertEqual(filtering.call_count, 3)

    def test_resume_preserves_or_explicitly_clears_host_and_invalidates_bin_reuse(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); host = root / 'host.fa'; host.write_text('>h\nACGT\n')
            args = pipeline.parse_args(['-1', 'raw.fq.gz', '-o', str(root), '-c', 'config.json'])
            original = pipeline.checkpoint_context(args, {})
            args.host = str(host)
            enabled = pipeline.checkpoint_context(args, {})
            self.assertEqual(original['qc'], enabled['qc'])
            self.assertNotEqual(original['reassembly'], enabled['reassembly'])
            (root / 'run.json').write_text(json.dumps({'arguments': vars(args)}))
            self.assertEqual(pipeline.parse_args(['--resume', str(root)]).host, str(host))
            self.assertIsNone(pipeline.parse_args(['--resume', str(root), '--no-host']).host)

    def test_batch_forwards_host_flags_and_rejects_modes_that_cannot_subtract_reads(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); host = root / 'host.fa'; host.write_text('>h\nACGT\n')
            flags = ['--source', str(root), '--host', str(host), '--host-cache-dir', str(root / 'cache'), '--host-keep-orphans', '--plan']
            options = batch.parse_args(flags)
            sample = batch.Sample('test', root / 'one.fq.gz', root / 'two.fq.gz', root / 'output')
            parsed = pipeline.parse_args(batch.pipeline_command(options, sample)[2:])
            self.assertEqual(parsed.host, str(host)); self.assertTrue(parsed.host_keep_orphans)
            self.assertEqual(parsed.host_cache_dir, str(root / 'cache'))
            for mode in ('--publish-only', '--existing-final-only'):
                with self.subTest(mode=mode), patch('sys.stderr', new=io.StringIO()):
                    with self.assertRaises(SystemExit): batch.parse_args(flags + [mode])


if __name__ == '__main__': unittest.main()
