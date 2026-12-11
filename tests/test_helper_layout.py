"""Public commands and portable assets must work outside the checkout directory."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import zipfile

from tests.graph_browser_fixture import fixture
from helper_script.metahopper_batch import batch_command


REPO = Path(__file__).resolve().parents[1]


class HelperLayoutTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.env = dict(os.environ)
        self.env.pop('PYTHONPATH', None)

    def tearDown(self):
        self.temp.cleanup()

    def invoke(self, script, *args):
        result = subprocess.run([sys.executable, str(REPO / script), *map(str, args)],
                                cwd=self.root, env=self.env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def test_every_public_command_can_show_help_from_an_unrelated_directory(self):
        scripts = [REPO / 'MetaHopper.py', *sorted((REPO / 'helper_script').glob('*.py'))]
        for script in scripts:
            if script.name == '__init__.py':
                continue
            with self.subTest(script=script.name):
                self.assertIn('usage:', self.invoke(script, '--help').stdout.lower())

    def test_batch_launches_the_current_pipeline_and_helper_paths(self):
        row = dict(read1='one.fq', run='Sample')
        for task in ('run', 'resume', 'postprocess', 'report'):
            with self.subTest(task=task):
                command = batch_command(row, task, [])
                self.assertTrue(Path(command[1]).is_file())
                result = subprocess.run(command[:2] + ['--help'], cwd=self.root,
                                        env=self.env, capture_output=True, text=True, timeout=60)
                self.assertEqual(result.returncode, 0, result.stderr)

    def test_report_command_rebuilds_html_and_zip_with_relocated_assets(self):
        run = self.root / 'Sample'
        fixture(run)
        self.invoke('helper_script/metahopper_report.py', '-i', run, '--bin-set', 'final')
        with zipfile.ZipFile(run / 'metahopper_portable.zip') as archive:
            html = archive.read('metahopper_report.html').decode()
            self.assertIn('window.metahopperPortableFile=function', html)
            self.assertIn('id="graph-open"', html)
            self.assertIn('final/bins/phylum/Test.fasta', archive.namelist())
            self.assertIn('assembly_graphs.final.json', archive.namelist())


if __name__ == '__main__':
    unittest.main()
