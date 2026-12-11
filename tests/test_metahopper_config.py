import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1].joinpath('helper_script/metahopper_config.py')


class ConfigSetupTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.home = Path(self.tmp.name) / 'new-user'
        self.root = self.home / 'databases/metahopper'
        self.output = self.home / '.config/metahopper/config.json'
        self.env = {key: value for key, value in os.environ.items()
                    if not key.startswith('MH_')}
        self.env['HOME'] = str(self.home)

    def prepare_databases(self, root=None):
        root = root or self.root
        for relative in ('nr/nr.dmnd', 'taxdump/nodes.dmp', 'taxdump/names.dmp',
                         'phyloflash/144/reference.fa', 'bakta/db/version.json'):
            path = root / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('fixture\n')

    def run_setup(self, *args):
        return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)],
                              env=self.env, text=True, capture_output=True)

    def test_fresh_home_creates_default_config_and_all_launchers(self):
        self.prepare_databases()
        self.assertFalse(self.output.parent.exists())
        result = self.run_setup()
        self.assertEqual(result.returncode, 0, result.stderr)
        config = json.loads(self.output.read_text())
        self.assertEqual(config['diamond_db'], str(self.root / 'nr/nr.dmnd'))
        self.assertEqual(config['tools']['checkm'],
                         ['conda', 'run', '--no-capture-output', '-n', 'checkm_env', 'checkm'])
        self.assertEqual(set(config['tools']),
                         {'tiara', 'phyloFlash.pl', 'unicycler', 'checkm', 'bakta'})

    def test_missing_databases_report_paths_without_creating_config(self):
        result = self.run_setup()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Database setup is incomplete', result.stderr)
        self.assertIn(str(self.root / 'taxdump/nodes.dmp'), result.stderr)
        self.assertFalse(self.output.parent.exists())

    def test_existing_config_is_never_overwritten(self):
        self.output.parent.mkdir(parents=True)
        original = '{"custom": "keep me"}\n'
        self.output.write_text(original)
        result = self.run_setup()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('already exists', result.stderr)
        self.assertEqual(self.output.read_text(), original)

    def test_empty_database_file_is_rejected(self):
        self.prepare_databases()
        (self.root / 'nr/nr.dmnd').write_text('')
        result = self.run_setup()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('missing or empty file', result.stderr)
        self.assertFalse(self.output.exists())

    def test_exported_paths_and_explicit_overrides_are_respected(self):
        self.prepare_databases()
        custom = self.home / 'shared data'
        self.prepare_databases(custom)
        self.env['MH_DB_ROOT'] = str(self.root)
        self.env['MH_NR'] = str(custom / 'nr/nr.dmnd')
        self.env['MH_PHYLOFLASH'] = str(custom / 'phyloflash/144')
        result = self.run_setup('--nr', self.root / 'nr/nr.dmnd')
        self.assertEqual(result.returncode, 0, result.stderr)
        config = json.loads(self.output.read_text())
        self.assertEqual(config['diamond_db'], str(self.root / 'nr/nr.dmnd'))
        self.assertEqual(config['phyloflash_db'], str(custom / 'phyloflash/144'))

    def test_custom_root_and_output_work_without_install_session_variables(self):
        custom = self.home / 'shared data'
        self.prepare_databases(custom)
        target = self.home / 'project/settings.json'
        result = self.run_setup('--db-root', custom, '--output', target)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(target.read_text())['bakta_db'], str(custom / 'bakta/db'))
        self.assertFalse(self.output.exists())


if __name__ == '__main__':
    unittest.main()
