import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

from tests.graph_browser_fixture import fixture
from helper_script.metahopper_package import create_package


class PortablePackageTests(unittest.TestCase):
    def test_stale_assembly_bin_or_graph_is_not_mixed_with_an_old_html(self):
        for logical in ['final/assembly/consolidated_contigs.fasta','final/bins/phylum/Test.fasta','assembly/preliminary_graph.gfa']:
            with self.subTest(logical=logical),tempfile.TemporaryDirectory() as directory:
                root=Path(directory);fixture(root)
                path=root/logical;path.write_bytes(path.read_bytes().replace(b'ACGT',b'TGCA',1))
                with self.assertRaisesRegex(ValueError,'changed'):create_package(root,log=lambda *_:None)
                self.assertFalse((root/'metahopper_portable.zip').exists())

    def test_complete_zip_preserves_download_paths_graphs_and_bin_fastas(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);report=fixture(root)
            (root/'qc').mkdir(); (root/'qc/fastp.json').write_text('{}')
            (root/'host_filter').mkdir(); (root/'host_filter/summary.json').write_text('{"counts":{"retained_reads":2}}')
            (root/'host_filter/retained.R1.fq.gz').write_bytes(b'not for sharing')
            (root/'work').mkdir(); (root/'work/large.bam').write_bytes(os.urandom(2000))
            original=report.read_bytes()
            result=create_package(root,log=lambda *_:None)
            self.assertEqual(result['status'],'completed')
            self.assertEqual(result['bytes'],(root/'metahopper_portable.zip').stat().st_size)
            self.assertEqual(report.read_bytes(),original)
            with zipfile.ZipFile(root/'metahopper_portable.zip') as archive:
                names=set(archive.namelist())
                for name in ['metahopper_report.html','final/assembly/consolidated_contigs.fasta','final/bins/phylum/Test.fasta','assembly/preliminary_graph.gfa','assembly_graphs.final.json','report_support/run_info.json','README.txt','portable_manifest.json','qc/fastp.json']: self.assertIn(name,names)
                self.assertNotIn('work/large.bam',names)
                self.assertIn('host_filter/summary.json',names)
                self.assertNotIn('host_filter/retained.R1.fq.gz',names)
                info=json.loads(archive.read('report_support/run_info.json'))
                self.assertIn('host_filter/summary.json',info['settings'])
                manifest=json.loads(archive.read('portable_manifest.json'))
                for name,entry in manifest['files'].items():self.assertEqual(len(archive.read(name)),entry['size'])
                html=archive.read('metahopper_report.html').decode()
                self.assertIn('metahopper-portable-assets',html);self.assertIn('Open companion folder',html)
                self.assertIn('data-sample-asset="final/bins/phylum/Test.fasta"',html)

    def test_write_failure_preserves_previous_delivery_and_cleans_temporary_archive(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);fixture(root);create_package(root,log=lambda *_:None)
            archive=root/'metahopper_portable.zip';previous=archive.read_bytes()
            with patch('zipfile.ZipFile.writestr',side_effect=OSError('disk full')):
                with self.assertRaisesRegex(OSError,'disk full'):create_package(root,log=lambda *_:None)
            self.assertEqual(archive.read_bytes(),previous)
            self.assertEqual(json.loads((root/'portable_package.json').read_text())['status'],'failed')
            self.assertFalse(list(root.glob('.metahopper-package-*')))

    def test_missing_linked_files_and_outside_symlinks_are_explicit_failures(self):
        with tempfile.TemporaryDirectory() as directory,tempfile.TemporaryDirectory() as external:
            root=Path(directory);report=fixture(root)
            report.write_text(report.read_text().replace('</body>','<a data-sample-asset="missing.fasta">Download</a></body>'))
            with self.assertRaises(FileNotFoundError):create_package(root,log=lambda *_:None)
            (root/'missing.fasta').symlink_to(Path(external)/'outside')
            (Path(external)/'outside').write_text('secret')
            with self.assertRaisesRegex(ValueError,'outside'):create_package(root,log=lambda *_:None)


if __name__=='__main__':unittest.main()
