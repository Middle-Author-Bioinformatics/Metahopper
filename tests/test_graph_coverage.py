"""Coverage provenance and supplied-graph CLI regressions with tiny inputs."""
import contextlib
import gzip
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock

import MetaHopper as pipeline
from tests.graph_browser_fixture import fixture
from helper_script.metahopper_graph import build_catalog
from helper_script._internal.metahopper_state import Checkpoints


class GraphCoverageTests(unittest.TestCase):
    def test_mapped_depth_zero_and_gfa_depth_have_distinct_provenance(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixture(root)
            graph = build_catalog(root)['graphs'][0]
            nodes = {node['id']: node for node in graph['nodes']}
            self.assertEqual(nodes['seg_1']['depth'], 0)
            self.assertEqual(nodes['seg_1']['depth_source'], 'mapped_contig')
            self.assertEqual(nodes['seg_2']['depth'], 50)  # GFA, not contig depth 10.
            self.assertNotIn('depth_source', nodes['seg_2'])
            self.assertIsNone(nodes['context']['depth'])

    def test_contig_depth_is_not_assigned_to_each_segment_of_a_path(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixture(root)
            gfa = root / 'assembly/preliminary_graph.gfa'
            gfa.write_text(gfa.read_text() + 'P\tpath\tseg_1+,context+\t0M\n')
            provenance = root / 'final/assembly/contig_provenance.tsv'
            provenance.write_text(provenance.read_text().replace('\tseg_1\n', '\tpath\n'))
            nodes = {n['id']: n for n in build_catalog(root)['graphs'][0]['nodes']}
            self.assertIsNone(nodes['seg_1']['depth'])
            self.assertIsNone(nodes['context']['depth'])

    def test_nonfinite_and_negative_depth_are_not_imported(self):
        for value in ('nan', 'inf', '-1', 'NA'):
            with self.subTest(value=value), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                fixture(root)
                table = root / 'final/classification/contig_classification.tsv'
                table.write_text(table.read_text().replace('\t1000\t0\n', f'\t1000\t{value}\n'))
                nodes = {n['id']: n for n in build_catalog(root)['graphs'][0]['nodes']}
                self.assertIsNone(nodes['seg_1']['depth'])


class SuppliedGraphTests(unittest.TestCase):
    def test_graph_requires_a_supplied_fasta(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            pipeline.parse_args(['-1', 'reads', '-o', 'out', '-c', 'config', '--assembly-graph', 'source.gfa'])

    def test_gzipped_graph_is_retained_and_mapped_without_running_an_assembler(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / 'source.fasta'
            source.write_text('>source_segment\n' + 'ACGT' * 250 + '\n')
            graph = root / 'source.gfa.gz'
            with gzip.open(graph, 'wt') as handle:
                handle.write('S\tsource_segment\t' + 'ACGT' * 250 + '\tdp:f:12\n')
            out = root / 'run'
            args = pipeline.parse_args(['-1', 'reads', '-o', str(out), '-c', 'config',
                                        '--assembly', str(source), '--assembly-graph', str(graph)])
            runner = Mock()
            checkpoints = Checkpoints(out, log=lambda _: None)
            pipeline.stage_assembly(runner, args, out, [], checkpoints)
            self.assertEqual((out / 'assembly/preliminary_graph.gfa.gz').read_bytes(), graph.read_bytes())
            result = build_catalog(out, stage='preliminary')
            self.assertEqual(result['counts']['matched_contigs'], 1)
            self.assertEqual(result['contigs']['source_segment'][0]['graph'], 'assembly/preliminary_graph.gfa.gz')
            runner.run.assert_not_called()


if __name__ == '__main__':
    unittest.main()
