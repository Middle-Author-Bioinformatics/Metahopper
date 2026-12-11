"""Preflight must block incomplete cohorts, not silently turn gaps into negatives."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from helper_script import metahopper_gene_content as gc
from helper_script._internal.metahopper_gene_content_validation import inspect_runs
from tests.pathway_test_fixture import fixture, write_csv


class GeneContentValidationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.run = self.root / 'Sample'
        self.directory = fixture(self.run)
        # Retain only the two successful fixture bins; no negative biological
        # calls are inferred from the fixture's deliberately failed/stale bins.
        for name in ('Failed', 'Stale'):
            (self.run / 'final/bins/genus' / (name + '.fasta')).unlink()
        (self.run / 'final/bins/genus/summary.tsv').write_text('bin\tcompleteness_percent\nA\t55\nZero\t0\n')
        for name in ('A', 'Zero'):
            self.annotate(name)

    def tearDown(self):
        self.temp.cleanup()

    def annotate(self, name):
        directory = self.run / 'final/annotation/genus' / name
        (directory / 'bakta').mkdir(parents=True, exist_ok=True)
        fasta = self.run / 'final/bins/genus' / (name + '.fasta')
        record = dict(status='completed', signature=dict(input_sha256=hashlib.sha256(fasta.read_bytes()).hexdigest()),
                      summary=dict(rank='genus', bin=name, status='completed'))
        (directory / 'result.json').write_text(json.dumps(record))
        (directory / 'bakta/annotation.json').write_text(json.dumps(dict(features=[
            dict(type='cds', gene='g1', locus='L1', contig=name+'_contig', start=1, stop=9, product='Synthetic')
        ])))

    def cli(self, *args):
        return subprocess.run([sys.executable, str(Path(gc.__file__)), '--source', str(self.root),
                               '-o', str(self.root / 'report'), *args], capture_output=True, text=True)

    def test_complete_negative_search_and_panel_limitation_pass(self):
        audit = inspect_runs([self.run])['validation']
        self.assertTrue(audit['passed'], audit)
        self.assertTrue(any(r['status'] == 'limitation' and 'c3' in r['detail'] for r in audit['rows']))
        self.assertTrue(any(r['analysis'] == 'CheckM' and r['detail'].endswith('0%') for r in audit['rows']))
        completed = self.cli()
        self.assertEqual(completed.returncode, 0, completed.stderr)
        payload = json.loads((self.root / 'report/gene_content.json').read_text())
        self.assertTrue(payload['validation']['passed'])
        matrix = payload['comparisons'][0]['hmm']
        self.assertNotIn('c3', [g['id'] for g in matrix['genes']])
        self.assertIn('Analysis validation passed', (self.root / 'report/gene_content.html').read_text())

    def test_missing_annotation_blocks_export_and_preserves_existing_dashboard(self):
        (self.run / 'final/annotation/genus/A/bakta/annotation.json').unlink()
        out = self.root / 'report'; out.mkdir()
        (out / 'gene_content.html').write_text('old dashboard')
        completed = self.cli()
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn('Bakta', completed.stdout)
        self.assertEqual((out / 'gene_content.html').read_text(), 'old dashboard')
        audit = json.loads((out / 'analysis_validation.json').read_text())
        self.assertFalse(audit['passed'])
        self.assertTrue((out / 'analysis_validation.tsv').exists())
        override = self.cli('--allow-incomplete')
        self.assertEqual(override.returncode, 0, override.stderr)
        self.assertIn('INCOMPLETE ANALYSES', (out / 'gene_content.html').read_text())
        for path in (out / 'taxa').glob('**/gene_content.html'):
            self.assertIn('INCOMPLETE ANALYSES', path.read_text())

    def test_incomplete_sample_directory_is_discovered_and_not_silently_ignored(self):
        unfinished = self.root / 'Interrupted'; unfinished.mkdir()
        (unfinished / 'run.json').write_text('{}')
        completed = self.cli('--check-only')
        self.assertNotEqual(completed.returncode, 0)
        audit = json.loads((self.root / 'report/analysis_validation.json').read_text())
        self.assertIn('Interrupted', audit['samples'])
        self.assertTrue(any(r['sample'] == 'Interrupted' and r['analysis'] == 'Bin inventory' and r['status'] == 'error' for r in audit['rows']))
        self.assertFalse((self.root / 'report/gene_content.html').exists())

    def test_missing_bin_is_distinct_from_deleted_fasta(self):
        audit = inspect_runs([self.run], bins=['Unrecovered'])['validation']
        self.assertTrue(audit['passed'])
        self.assertTrue(any(r['bin'] == 'Unrecovered' and r['status'] == 'not_recovered' for r in audit['rows']))
        (self.run / 'final/bins/genus/A.fasta').unlink()
        audit = inspect_runs([self.run])['validation']
        self.assertTrue(any(r['bin'] == 'A' and r['analysis'] == 'Bin FASTA' and r['status'] == 'error' for r in audit['rows']))

    def test_missing_checkm_blocks_automatic_selection_including_unselected_bins(self):
        (self.run / 'final/bins/genus/summary.tsv').write_text('bin\tcompleteness_percent\nA\t55\nZero\tNA\n')
        completed = self.cli()
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn('Zero / CheckM', completed.stdout)
        self.assertTrue(inspect_runs([self.run], bins=['A'], require_quality=False)['validation']['passed'])

    def test_only_current_explicit_nonbacterial_scope_skip_is_expected(self):
        directory = self.run / 'final/annotation/genus/A'
        reason = 'Bakta requires bacterial bins; observed domains: Eukaryota'
        (directory / 'result.json').write_text(json.dumps(dict(status='skipped', summary=dict(rank='genus', bin='A', status='skipped', reason=reason))))
        fasta = self.run / 'final/bins/genus/A.fasta'
        modules = dict(input_sha256=hashlib.sha256(fasta.read_bytes()).hexdigest(), bakta=dict(status='skipped', reason=reason))
        (directory / 'modules.json').write_text(json.dumps(modules))
        inputs = inspect_runs([self.run])
        self.assertTrue(inputs['validation']['passed'])
        self.assertTrue(any(r['analysis'] == 'Bakta' and r['status'] == 'not_applicable' for r in inputs['validation']['rows']))
        data = gc.comparison(inputs['observed'])
        self.assertEqual(data['matrix'][0][0]['state'], 'Outside Bakta scope')
        modules['input_sha256'] = '0' * 64
        (directory / 'modules.json').write_text(json.dumps(modules))
        self.assertFalse(inspect_runs([self.run])['validation']['passed'])

    def test_missing_tables_unfinished_manifest_and_stale_inputs_are_errors(self):
        manifest = self.directory / 'run_manifest.json'; original = manifest.read_text()
        manifest.write_text('{}')
        audit = inspect_runs([self.run])['validation']
        self.assertTrue(any(r['status'] == 'error' and 'finished' in r['detail'] for r in audit['rows']))
        manifest.write_text(original)
        summary = self.directory / 'pathway_summary.long.csv'; content = summary.read_text(); summary.unlink()
        audit = inspect_runs([self.run])['validation']
        self.assertTrue(any(r['status'] == 'error' and 'pathway_summary.long.csv' in r['detail'] for r in audit['rows']))
        summary.write_text(content)
        (self.run / 'final/bins/genus/A.fasta').write_text('>changed\nACGT\n')
        audit = inspect_runs([self.run])['validation']
        self.assertTrue(any(r['bin'] == 'A' and r['analysis'] == 'PathwayGenie' and 'stale_input' in r['detail'] for r in audit['rows']))

    def test_missing_component_rows_or_inconsistent_positive_hits_block(self):
        path = self.directory / 'component_evidence.long.csv'
        with path.open() as handle:
            reader = csv.DictReader(handle); fields = reader.fieldnames; rows = list(reader)
        rows = [r for r in rows if (r['bin_id'], r['component']) != ('A', 'c2')]
        next(r for r in rows if r['bin_id'] == 'A' and r['component'] == 'c1')['state'] = 'not_detected'
        write_csv(path, rows, fields)
        audit = inspect_runs([self.run])['validation']
        errors = ' '.join(r['detail'] for r in audit['rows'] if r['status'] == 'error')
        self.assertIn('c2: component evidence row missing', errors)
        self.assertIn('c1: component state disagrees', errors)

    def test_check_only_writes_audit_and_no_dashboard_even_without_qualifying_genus(self):
        (self.run / 'final/bins/genus/summary.tsv').write_text('bin\tcompleteness_percent\nA\t0\nZero\t0\n')
        completed = self.cli('--check-only')
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertTrue((self.root / 'report/analysis_validation.tsv').exists())
        self.assertFalse((self.root / 'report/gene_content.html').exists())


if __name__ == '__main__':
    unittest.main()
