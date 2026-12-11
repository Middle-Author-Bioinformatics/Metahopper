"""Explicit local cohorts must not guess libraries, publish, or hide failures."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from helper_script import metahopper_batch as cli
from helper_script import metahopper_provenance as provenance


class LocalCLITests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.root = Path(self.temp.name)
        self.path = self.root / 'samples.tsv'
        self.logs = self.root / 'logs'
        for name in ('One', 'Two'):
            run = self.root / name; run.mkdir(); (run / 'run.json').write_text('{}')
            (self.root / (name + '.fq')).write_text('@r\nACGT\n+\nIIII\n')
        self.path.write_text('sample\trun\tread1\tread2\nOne\tOne\tOne.fq\t\nTwo\tTwo\tTwo.fq\t\n')

    def tearDown(self): self.temp.cleanup()

    def batch(self, *extra):
        return cli.batch(['--manifest', str(self.path), '--task', 'postprocess', '--log-dir', str(self.logs), *extra])

    def test_relative_paths_single_reads_and_plan_have_no_cloud_or_side_effects(self):
        rows = cli.manifest_rows(self.path, 'run')
        cmd = cli.batch_command(rows[0], 'run', ['-c', 'site.json', '--checkm'])
        self.assertEqual(cmd[cmd.index('-1') + 1], str(self.root / 'One.fq'))
        self.assertNotIn('-2', cmd)
        self.assertFalse(any('publish' in part or 'aws' in part for part in cmd))
        with patch.object(cli.subprocess, 'call') as launch:
            self.assertEqual(self.batch('--plan'), 0)
            launch.assert_not_called()
        self.assertFalse(self.logs.exists())

    def test_duplicate_names_output_aliases_missing_reads_and_managed_overrides_fail(self):
        for content in ('sample\trun\tread1\nA\tOne\tOne.fq\nA\tTwo\tTwo.fq\n',
                        'sample\trun\tread1\nA\tOne\tOne.fq\nB\tOne\tTwo.fq\n',
                        'sample\trun\tread1\nA\tOne\tmissing.fq\n'):
            self.path.write_text(content)
            with self.assertRaises(ValueError): cli.manifest_rows(self.path, 'run')
        with self.assertRaises(ValueError): cli.batch_command(dict(run='One'), 'resume', ['--resume', 'Other'])
        for flag in ('--output', '--outp', '--inp'):
            with self.assertRaises(ValueError): cli.batch_command(dict(run='One'), 'report', [flag, 'Shared'])

    def test_saved_result_tasks_do_not_require_archived_fastqs_from_unused_columns(self):
        (self.root / 'One.fq').unlink()
        self.assertEqual(len(cli.manifest_rows(self.path, 'report')), 2)
        with self.assertRaises(ValueError): cli.manifest_rows(self.path, 'run')

    def test_keep_going_runs_other_samples_and_still_returns_failure(self):
        with patch.object(cli.subprocess, 'call', side_effect=[1, 0]) as launch:
            self.assertEqual(self.batch('--keep-going', '--', '-c', 'site.json'), 1)
            self.assertEqual(launch.call_count, 2)
        rows = json.loads((self.logs / 'batch_status.json').read_text())
        self.assertEqual([r['status'] for r in rows], ['failed', 'completed'])
        self.assertEqual(len(list(self.logs.glob('*.log'))), 2)

    def test_default_stops_after_failure_and_detects_soft_pipeline_stage_failures(self):
        with patch.object(cli.subprocess, 'call', return_value=1) as launch:
            self.assertEqual(self.batch(), 1); self.assertEqual(launch.call_count, 1)
        (self.root / 'One/pipeline_status.json').write_text(json.dumps(dict(status='completed_with_warnings', steps={'annotation': {'status': 'failed'}})))
        with patch.object(cli.subprocess, 'call', return_value=0):
            code = cli.batch(['--manifest', str(self.path), '--task', 'resume', '--log-dir', str(self.logs)])
        self.assertEqual(code, 1)
        self.assertIn('annotation', json.loads((self.logs / 'batch_status.json').read_text())[0]['reason'])

    def test_provenance_audit_explains_mixed_sources_and_rejects_duplicate_versions(self):
        assembly = self.root / 'One/final/assembly'; assembly.mkdir(parents=True)
        (assembly / 'consolidated_contigs.fasta').write_text('>o\nAAAA\n>r\nGGGGGG\n')
        path = assembly / 'contig_provenance.tsv'
        path.write_text('final_contig\tsource_rank\tsource_bin\tsource_type\no\tgenus\tSodalis\toriginal\nr\tgenus\tWolbachia\treassembled\n')
        outcome = self.root / 'One/reassembly/genus/Sodalis'; outcome.mkdir(parents=True)
        (outcome / 'result.json').write_text(json.dumps(dict(outcome='rejected_sequence_loss', reason='retained 68%')))
        export = self.root / 'sources.tsv'
        self.assertEqual(provenance.provenance(['-i', str(self.root / 'One'), '-o', str(export)]), 0)
        with export.open() as handle: rows = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual([r['source_type'] for r in rows], ['original', 'reassembled'])
        self.assertEqual(rows[0]['reassembly_outcome'], 'rejected_sequence_loss')
        self.assertEqual(sum(int(r['total_length_bp']) for r in rows), 10)
        path.write_text(path.read_text().replace('Wolbachia', 'Sodalis'))
        with self.assertRaisesRegex(ValueError, 'Both original and reassembled'): provenance.provenance(['-i', str(self.root / 'One')])



class SummaryTests(unittest.TestCase):
    def test_saved_metrics_missing_analysis_and_portable_exports(self):
        from helper_script import metahopper_summary as summary
        from tests.graph_browser_fixture import fixture
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);run=root/'Sample';run.mkdir();fixture(run)
            (run/'run.json').write_text(json.dumps({'status':'completed','version':'1.226'}))
            bin_dir=run/'final/bins/phylum'
            (bin_dir/'summary.tsv').write_text('bin\tcompleteness_percent\tcontamination_percent\nTest\t95\t2\n')
            interrupted=root/'Interrupted';interrupted.mkdir();(interrupted/'run.json').write_text('{"status":"failed"}')
            data=summary.collect([run,interrupted],'phylum')
            self.assertEqual(data['bins'][0]['completeness_percent'],95)
            self.assertEqual(data['samples'][0]['bins_with_quality'],1)
            self.assertEqual(data['samples'][1]['run_status'],'failed')
            self.assertIn('No saved final bins',data['samples'][1]['note'])
            self.assertEqual(data['samples'][0]['pathway_status'],'unavailable')
            data['bins'][0]['bin']='<script>unsafe</script>'
            summary.write_outputs(data,root/'Summary')
            import zipfile
            with zipfile.ZipFile(root/'Summary/metahopper_summary.zip') as archive:
                self.assertEqual(len(archive.namelist()),5)
                html=archive.read('metahopper_summary.html').decode()
                self.assertIn('&lt;script&gt;unsafe',html);self.assertNotIn('<script>unsafe',html)
                self.assertIn('95',archive.read('bin_summary.tsv').decode())
            with self.assertRaisesRegex(ValueError,'unique'):summary.collect([run,run])

if __name__ == '__main__': unittest.main()
