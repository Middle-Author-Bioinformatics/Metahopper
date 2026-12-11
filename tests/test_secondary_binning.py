"""Input/provenance and external-tool contract checks; not a binning accuracy benchmark."""
import copy
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

from helper_script import metahopper_binning as b
# A deliberately synthetic contract fixture. It emits SAM and uses pysam's
# actual sorting/merging/indexing; its 'binners' only copy contigs, not ML results.
TOOL = r'''
import gzip,json,sys
from pathlib import Path
import pysam
name,*a=sys.argv[1:]
if '--help' in a or '-h' in a or '--version' in a:
 print('SYNTHETIC CONTRACT TOOL: --minContig --minClsSize --seed --outputDepth --taxonomy --bamdir --minfasta -a -o -p -d -s');sys.exit(0)
def val(k):return a[a.index(k)+1]
def fasta(p):
 result=[]
 for line in Path(p).read_text().splitlines():
  if line.startswith('>'):result.append([line[1:].split()[0],''])
  else:result[-1][1]+=line
 return result
if name=='minimap2':
 if '-d' in a:Path(val('-d')).write_text(a[-1]);sys.exit(0)
 refindex=next(i for i,v in enumerate(a) if v.endswith('.mmi'));ref=Path(a[refindex]).read_text();seqs=fasta(ref)
 print('@HD\tVN:1.6\tSO:unsorted'.replace('\\t','\t'))
 for cid,seq in seqs:print('@SQ\tSN:'+cid+'\tLN:'+str(len(seq)))
 for p in a[refindex+1:]:
  op=gzip.open if p.endswith('.gz') else open
  with op(p,'rt') as h:
   while True:
    head=h.readline()
    if not head:break
    seq=h.readline().strip();h.readline();qual=h.readline().strip()
    print('\t'.join([head[1:].split()[0],'0',seqs[0][0],'1','60',str(len(seq))+'M','*','0','0',seq,qual]))
elif name=='samtools':
 if a[0]=='view':
  with pysam.AlignmentFile('-', 'r') as src,pysam.AlignmentFile('-', 'wb',header=src.header) as dst:
   for r in src:
    if not r.flag&2308:dst.write(r)
 elif a[0]=='sort':pysam.sort(*a[1:])
 elif a[0]=='merge':pysam.merge(*a[1:])
 elif a[0]=='index':pysam.index(*a[1:])
elif name=='depth':Path(val('--outputDepth')).write_text('synthetic depth\n')
elif name=='metabat2':
 p=Path(val('-o')+'.1.fa');p.parent.mkdir(parents=True,exist_ok=True);p.write_text(Path(val('-i')).read_text())
elif name in ('vamb','comebin'):
 root=Path(val('--outdir' if name=='vamb' else '-o'));folder=root/('bins' if name=='vamb' else 'comebin_res/comebin_res_bins');folder.mkdir(parents=True)
 (folder/'synthetic.fna').write_text(Path(val('--fasta' if name=='vamb' else '-a')).read_text())
else:raise SystemExit('unknown synthetic tool')
'''


class SecondaryBinningTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.root = Path(self.tmp.name)
        self.run = self.root / 'Sample'; self.output = self.root / 'CandidateBins'; self.output.mkdir()
        (self.run / 'final/assembly').mkdir(parents=True)
        (self.run / 'final/classification').mkdir()
        (self.run / 'run.json').write_text(json.dumps(dict(status='completed', arguments={})))
        self.records = {name: 'ACGT'*1250 for name in ('MH_original_A_0000001', 'MH_reassembled_B_0000001', 'euk', 'viral', 'unknown', 'tiara_prok')}
        self.assembly = self.run / 'final/assembly/consolidated_contigs.fasta'
        self.assembly.write_text(''.join('>'+cid+'\n'+seq+'\n' for cid,seq in self.records.items()))
        self.classification = self.run / 'final/classification/contig_classification.tsv'
        b.table(self.run / 'final/assembly/contig_provenance.tsv', [dict(final_contig=cid,source_type='reassembled' if cid.startswith('MH_reassembled') else 'original',source_bin='Source',source_record='native_'+cid) for cid in self.records], ['final_contig','source_type','source_bin','source_record'])
        self.rows = [dict(contig=cid,length_bp=len(seq),domain='Bacteria' if cid.startswith('MH_') else 'Eukaryota' if cid=='euk' else 'Viruses' if cid=='viral' else 'Unclassified',phylum='Pseudomonadota',genus='Alpha' if '_A_' in cid else 'Beta',tiara_class='prokarya' if cid=='tiara_prok' else 'unknown') for cid,seq in self.records.items()]
        self.write_classes()
        qc = self.run / 'qc'; qc.mkdir()
        for name in ('qc.R1.fq.gz','qc.R2.fq.gz','qc.single.fq.gz'):
            with gzip.open(qc/name,'wt') as h:h.write('@r\nACGT\n+\nIIII\n')
        (qc/'read_manifest.json').write_text(json.dumps(dict(schema='metahopper-reads-2',paired_input=True,unmerged_pairs=1,single_reads=1)))
        tool=self.root/'synthetic_tools.py';tool.write_text(TOOL)
        self.tools={name:[sys.executable,str(tool),native] for name,native in [('minimap2','minimap2'),('samtools','samtools'),('metabat2','metabat2'),('jgi_summarize_bam_contig_depths','depth'),('vamb','vamb'),('comebin','comebin')]}

    def tearDown(self):self.tmp.cleanup()

    def write_classes(self):
        b.table(self.classification,self.rows,['contig','length_bp','domain','phylum','genus','tiara_class'])

    def test_positive_prokaryotic_filter_keeps_both_final_source_types_and_excludes_euk_viral_unknown(self):
        before=b.sha(self.assembly)
        prepared=b.prepare(self.run,self.output)
        self.assertEqual(prepared['selected_contigs'],2)
        self.assertEqual({cid for cid,_ in b.fasta(self.output/'contigs.fasta')},{cid for cid in self.records if cid.startswith('MH_')})
        self.assertEqual(b.sha(self.assembly),before)
        self.assertIn('source_provenance.tsv',prepared['files'])
        self.assertEqual({r['original_source_type'] for r in b.read_table(self.output/'contigs.tsv',['original_source_type'])},{'original','reassembled'})
        self.assertEqual(b.prepare(self.run,self.output),prepared)
        other=self.root/'WithUnknown';other.mkdir()
        self.assertEqual(b.prepare(self.run,other,include_unclassified=True)['selected_contigs'],3)
        self.assertEqual(b.taxonomy_path(self.rows[0]),'Bacteria;Pseudomonadota')

    def test_conflicts_viral_unknown_and_length_have_explicit_policies(self):
        self.assertEqual(b.selection(dict(domain='Eukaryota',tiara_class='prokarya'),5000,2500,True),(False,'eukaryotic_taxonomy'))
        self.assertFalse(b.selection(dict(domain='Unclassified',tiara_class='organelle'),5000,2500,True)[0])
        self.assertFalse(b.selection(dict(domain='Bacteria'),1000,2500,False)[0])
        self.assertTrue(b.selection(dict(domain='Archaea'),5000,2500,False)[0])

    def test_source_changes_missing_rows_duplicate_ids_and_modified_prepared_files_fail(self):
        b.prepare(self.run,self.output)
        (self.output/'contigs.fasta').write_text('>changed\nAA\n')
        with self.assertRaisesRegex(ValueError,'Prepared file changed'):b.load_inputs(self.output)
        for folder,alter in [('Missing',lambda rows:rows[1:]),('Duplicate',lambda rows:rows+[rows[0]])]:
            location=self.root/folder;location.mkdir();self.rows=alter(copy.deepcopy(self.rows));self.write_classes()
            with self.assertRaises(ValueError):b.prepare(self.run,location)

    def test_bam_reference_order_lengths_and_sorting_are_checked(self):
        import pysam
        path=self.root/'test.bam'
        with pysam.AlignmentFile(str(path),'wb',header={'HD':{'SO':'coordinate'},'SQ':[{'SN':'a','LN':5000}]}):pass
        b.check_bam(path,['a'],[5000])
        with self.assertRaisesRegex(ValueError,'reference identifiers'):b.check_bam(path,['b'],[5000])
        with self.assertRaisesRegex(ValueError,'reference identifiers'):b.check_bam(path,['a'],[4000])

    def test_mapping_combines_disjoint_streams_reuses_verified_bams_and_rejects_extra_libraries(self):
        import pysam
        b.prepare(self.run,self.output)
        mapped=b.map_reads(self.output,self.tools,[],2)
        with pysam.AlignmentFile(str(self.output/'bams/Sample.bam'),'rb') as bam:self.assertEqual(sum(1 for _ in bam),3)
        self.assertEqual(b.map_reads(self.output,self.tools,[],2),mapped)
        shutil=__import__('shutil');shutil.copyfile(self.output/'bams/Sample.bam',self.output/'bams/Untracked.bam')
        with self.assertRaisesRegex(ValueError,'untracked'):b.map_reads(self.output,self.tools,[],2)

    def test_host_subtracted_reads_are_used_instead_of_unfiltered_qc_streams(self):
        host=self.run/'host_filter';host.mkdir()
        with gzip.open(host/'retained.single.fq.gz','wt') as h:h.write('@retained\nACGT\n+\nIIII\n')
        (host/'summary.json').write_text(json.dumps(dict(schema='metahopper-host-filter-1',counts=dict(retained_pairs=0,retained_singles=1))))
        (self.run/'run.json').write_text(json.dumps(dict(status='completed',arguments=dict(host='/data/host.fasta'))))
        libs=b.read_libraries([self.run])
        self.assertTrue(libs[0]['host_filtered'])
        self.assertFalse(libs[0]['reads'].paired)
        self.assertEqual([p.name for p in libs[0]['reads'].singles],['retained.single.fq.gz'])

    def test_source_provenance_changes_are_not_silently_reused(self):
        b.prepare(self.run,self.output)
        path=self.run/'final/assembly/contig_provenance.tsv';path.write_text(path.read_text().replace('native_','changed_'))
        with self.assertRaisesRegex(ValueError,'source provenance changed'):b.load_inputs(self.output)

    def test_all_three_command_contracts_export_portable_independent_bins_without_raw_reads_or_bams(self):
        b.prepare(self.run,self.output);b.map_reads(self.output,self.tools,[],2)
        original=b.sha(self.assembly)
        for method in b.METHODS:
            with self.subTest(method=method):
                b.execute_method(self.output,method,self.tools,2,'cpu',42,10000)
                summary=b.read_table(self.output/method/'summary.tsv',['bin','multiple_named_genera'])
                self.assertEqual(summary[0]['multiple_named_genera'],'True')
                self.assertEqual(summary[0]['completeness_percent'],'')
                self.assertEqual(len(list((self.output/method/'bins').glob('*.fasta'))),1)
                b.execute_method(self.output,method,self.tools,2,'cpu',42,10000)
        with zipfile.ZipFile(self.output/'alternative_binning.zip') as z:
            self.assertTrue(all(method+'/summary.tsv' in z.namelist() for method in b.METHODS))
            self.assertFalse(any('/raw/' in n or n.endswith(('.bam','.fq.gz','.pt')) for n in z.namelist()))
            self.assertIn('selection.tsv',z.namelist())
            self.assertIn('source_provenance.tsv',z.namelist())
        self.assertEqual(b.sha(self.assembly),original)
        commands=b.method_commands(self.output,'taxvamb',self.tools,2,'cpu',42,10000)
        self.assertEqual(commands[0][-1],'-o')  # Explicitly disable accidental C-based binsplitting.

    def test_main_pipeline_adapter_reuses_mapping_archives_changed_versions_and_packages_results(self):
        # Raise the two positive contigs above the main adapter's bin export minimum.
        for row in self.rows:
            if row['contig'].startswith('MH_'):
                self.records[row['contig']] = 'ACGT' * 7500; row['length_bp'] = 30000
        self.assembly.write_text(''.join('>'+cid+'\n'+seq+'\n' for cid,seq in self.records.items()))
        self.write_classes()
        config = {'tools':self.tools}
        record = b.run_pipeline_methods(self.run,config,['metabat2'],2)
        output = self.run / 'binning'
        self.assertTrue(record.is_file())
        self.assertTrue(list((output/'metabat2/bins').glob('*.fasta')))
        mapping = (output/'mapping.json').read_bytes(); result = (output/'metabat2/result.json').read_bytes()
        b.run_pipeline_methods(self.run,config,['metabat2'],2)
        self.assertEqual(mapping,(output/'mapping.json').read_bytes())
        self.assertEqual(result,(output/'metabat2/result.json').read_bytes())
        from helper_script.metahopper_package import binning_assets
        paths, status = binning_assets(self.run,lambda *_:None)
        self.assertEqual(status,'completed')
        self.assertTrue(any('/bins/' in name and name.endswith('.fasta') for name in paths))
        self.assertFalse(any('/raw/' in name or '/bams/' in name for name in paths))
        # The main report ZIP carries these candidate FASTAs, never their BAMs/raw files.
        import argparse
        from helper_script.metahopper_report import RunLayout, build_report
        from helper_script.metahopper_package import create_package
        (self.run/'final/bins').mkdir(exist_ok=True)
        args = argparse.Namespace(min_length=0,max_points=25000,include_uncoordinated=False,
            no_fasta_stats=False,title=None,graph=[],graph_max_nodes=4000000)
        (self.run/'metahopper_report.html').write_text(build_report(RunLayout(self.run,'final'),args))
        create_package(self.run,log=lambda *_:None)
        with zipfile.ZipFile(self.run/'metahopper_portable.zip') as archive:
            self.assertTrue(paths <= set(archive.namelist()))
            self.assertFalse(any('/bams/' in n or '/raw/' in n for n in archive.namelist()))
        bam = next((output/'bams').glob('*.bam'));Path(str(bam)+'.bai').unlink()
        b.run_pipeline_methods(self.run,config,['metabat2'],2)
        self.assertEqual(len(list(self.run.glob('binning.previous-*'))),1)
        # Source changes make saved candidates ineligible for a current package.
        self.classification.write_text(self.classification.read_text().replace('Alpha','Changed'))
        paths,status = binning_assets(self.run,lambda *_:None)
        self.assertFalse(paths);self.assertIn('omitted',status)
        b.run_pipeline_methods(self.run,config,['metabat2'],2)
        self.assertEqual(len(list(self.run.glob('binning.previous-*'))),2)

    def test_normalization_rejects_overlap_unknown_contigs_or_altered_sequences(self):
        b.prepare(self.run,self.output)
        folder=self.output/'metabat2/raw';folder.mkdir(parents=True)
        reference=(self.output/'contigs.fasta').read_text()
        (folder/'bin.1.fa').write_text(reference);(folder/'bin.2.fa').write_text(reference)
        with self.assertRaisesRegex(ValueError,'Overlapping'):b.normalize(self.output,'metabat2',10000)
        (folder/'bin.2.fa').unlink();(folder/'bin.1.fa').write_text('>unknown_native\nAAAA\n')
        with self.assertRaisesRegex(ValueError,'does not match'):b.normalize(self.output,'metabat2',10000)

    def test_failed_native_run_keeps_failed_manifest_and_does_not_publish_package(self):
        b.prepare(self.run,self.output);b.map_reads(self.output,self.tools,[],2)
        with patch.object(b,'run_command',side_effect=ValueError('synthetic native failure')):
            with self.assertRaisesRegex(ValueError,'native failure'):b.execute_method(self.output,'metabat2',self.tools,2,'cpu',42,10000)
        self.assertEqual(json.loads((self.output/'metabat2/result.json').read_text())['status'],'failed')
        self.assertFalse((self.output/'alternative_binning.zip').exists())
        b.package(self.output)
        with zipfile.ZipFile(self.output/'alternative_binning.zip') as z:self.assertIn('metabat2/result.json',z.namelist())
        with self.assertRaisesRegex(ValueError,'retained'):b.execute_method(self.output,'metabat2',self.tools,2,'cpu',42,10000)

    def test_cli_invalid_workspace_does_not_write_into_canonical_run(self):
        with self.assertRaises(SystemExit): b.main(['prepare','-i',str(self.run),'-o',str(self.run)])


if __name__=='__main__':unittest.main()
