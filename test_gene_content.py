"""Gene-content evidence and plot-export regressions with tiny source tables."""
import argparse
import csv
import hashlib
import json
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

import metahopper_gene_content as gc


class GeneContentTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def table(self, rows):
        path = self.root / 'calls.csv'
        with path.open('w', newline='') as handle:
            csv.writer(handle).writerows(rows)
        return path

    def test_source_statuses_blanks_trailing_column_and_trna_counts(self):
        path = self.table([['gene_name', 'gene_type', 'funct_category', 'A', 'B', ''],
                           ['rplA', 'Protein', 'Translation', 'Functional', 'Pseudogene', ''],
                           ['hisG', 'Protein', 'Biosynthesis', 'Absent', '', ''],
                           ['CAT', 'tRNA', 'RNA', '3', 'Putative', '']])
        data = gc.import_symcap(path)
        self.assertEqual(data['matrix'][0][2]['copies'], 3)
        self.assertEqual(data['matrix'][1][1]['state'], 'Not assessed')
        self.assertEqual(data['matrix'][1][0]['state'], 'Pseudogene')
        ordered = gc.order_columns(data, exclude_trna=True)
        self.assertEqual([g['id'] for g in ordered['genes']], ['hisG', 'rplA'])
        self.assertEqual(ordered['matrix'][0][0]['state'], 'Absent')
        self.assertEqual(data['source_sha256'], hashlib.sha256(path.read_bytes()).hexdigest())

    def test_bad_status_duplicate_genes_and_genome_names_are_rejected(self):
        header = ['gene_name', 'gene_type', 'funct_category', 'A']
        for rows in ([header, ['gene', 'Protein', 'T', 'nonsense']],
                     [header, ['gene', 'Protein', 'T', '2']],
                     [header, ['gene', 'Protein', 'T', 'Absent'], ['gene', 'Protein', 'T', 'Functional']],
                     [['gene_name', 'gene_type', 'funct_category', 'A', 'A'], ['gene', 'Protein', 'T', 'Absent', 'Absent']]):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                gc.import_symcap(self.table(rows))

    def test_svg_html_and_tsv_preserve_evidence_without_executing_markup(self):
        path = self.table([['gene_name', 'gene_type', 'funct_category', '</script><script>BAD</script>'],
                           ['<gene>', 'Protein', 'T', 'Functional']])
        data = gc.import_symcap(path)
        out = self.root / 'report'
        gc.write_outputs(data, out)
        ET.fromstring((out / 'gene_content.svg').read_text())
        html = (out / 'gene_content.html').read_text()
        self.assertNotIn('</script><script>BAD', html)
        self.assertIn('&lt;gene&gt;', html)
        self.assertIn('Functional', (out / 'gene_content.tsv').read_text())
        self.assertEqual(json.loads((out / 'gene_content.json').read_text())['matrix'], data['matrix'])

    def make_run(self, name='Sample'):
        root = self.root / name
        directory = root / 'final/annotation/genus/Sulcia'
        directory.mkdir(parents=True)
        fasta = root / 'final/bins/genus/Sulcia.fasta'
        fasta.parent.mkdir(parents=True)
        fasta.write_text('>c1\nACGTACGT\n')
        summary = dict(rank='genus', bin='Sulcia', status='completed')
        result = dict(status='completed', signature=dict(input_sha256=hashlib.sha256(fasta.read_bytes()).hexdigest()), summary=summary)
        (directory / 'result.json').write_text(json.dumps(result))
        (directory / 'bakta').mkdir()
        features = [dict(type='cds', locus='L1', gene='hisG', contig='c1', start=1, stop=3, strand='+', product='Test'),
                    dict(type='cds', locus='L2', gene='rplA', contig='c1', start=4, stop=8, strand='+', pseudogene={'description': 'disrupted'})]
        (directory / 'bakta/annotation.json').write_text(json.dumps(dict(features=features)))
        return root, fasta

    def test_annotation_detections_are_not_promoted_to_function_or_absence(self):
        root, fasta = self.make_run()
        panel = [dict(id=g, type='Protein', category='T') for g in ('hisG', 'rplA', 'missing')]
        data = gc.from_runs([root], bins=['Sulcia', 'Nasuia'], panel=panel)
        self.assertEqual([c['state'] for c in data['matrix'][0]], ['Detected', 'Pseudogene', 'Not detected'])
        self.assertTrue(all(c['state'] == 'Not assessed' for c in data['matrix'][1]))
        self.assertEqual(data['genomes'][0]['length_bp'], 8)
        self.assertEqual(data['genomes'][0]['gc_percent'], 50)
        self.assertEqual(data['genomes'][0]['cds'], 2)
        self.assertIn('L2', data['matrix'][0][1]['evidence'])
        # A previous annotation cannot support calls for newly changed bins.
        fasta.write_text('>other\nACGT\n')
        stale = gc.from_runs([root], bins=['Sulcia'], panel=panel)
        self.assertTrue(all(c['state'] == 'Not assessed' for c in stale['matrix'][0]))

    def test_rank_path_escape_is_rejected(self):
        root, _ = self.make_run()
        with self.assertRaises(ValueError):
            gc.from_runs([root], rank='../genus')


if __name__ == '__main__':
    unittest.main()
