"""Dual matrices must preserve HMM calls independently of Bakta gene names."""
import copy
import json
from pathlib import Path
import tempfile
import unittest

from helper_script import metahopper_gene_content as gc
from helper_script._internal import metahopper_gene_content_hmm as hmm
from helper_script._internal.metahopper_pathway_view import read_results
from tests.pathway_test_fixture import fixture


class HMMGeneContentTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)/'Sample'
        self.directory=fixture(self.root)
        self.data=read_results(self.directory,self.root,include_sequences=False,include_assets=False)
        self.annotation=dict(genomes=[dict(id='Sample/'+name,sample='Sample',bin=name,status='not assessed',completeness_percent=55) for name in ('A','Zero','Failed','Stale')],genes=[],matrix=[[],[],[],[]])

    def tearDown(self):self.temp.cleanup()

    def test_accepted_candidates_unassayed_and_stale_rows_stay_distinct(self):
        result=hmm.comparison(self.annotation,{'Sample':dict(data=self.data,error='')})
        self.assertEqual([g['id'] for g in result['genes']],['c1','c2'])
        self.assertEqual([c['state'] for c in result['matrix'][0]],['Detected','Detected'])
        self.assertEqual([c['state'] for c in result['matrix'][1]],['Candidate hit','Not detected'])
        self.assertEqual(result['matrix'][0][0]['copies'],1)
        self.assertTrue(all(c['state']=='Not assessed' for row in result['matrix'][2:] for c in row))
        self.assertEqual(result['genomes'][0]['status'],'assessed')
        self.assertEqual([g['id'] for g in result['excluded_components']], ['c3'])
        self.assertIn('SYNTHETIC_c1',result['matrix'][0][0]['evidence'])
        self.assertIn('1e-20',result['matrix'][0][0]['evidence'])
        self.assertEqual(result['matrix'][0][1]['hits'][0]['target_call'],'shared_family')
        self.assertNotIn('Pseudogene',{c['state'] for row in result['matrix'] for c in row})
        self.assertTrue(all('aa' not in h and 'nt' not in h for row in result['matrix'] for c in row for h in c['hits']))

    def test_different_panels_missing_component_rows_and_fusion_only_calls(self):
        annotation=copy.deepcopy(self.annotation)
        for meta in annotation['genomes']:meta['sample']='Second'
        second=copy.deepcopy(self.data)
        second['definitions']=[r for r in second['definitions'] if r['component']!='c2']
        second['components']=[r for r in second['components'] if r['component']!='c3']
        result=hmm.comparison(annotation,{'Sample':dict(data=self.data),'Second':dict(data=second)})
        self.assertEqual([c['state'] for c in result['matrix'][0]],['Detected'])
        self.assertEqual({g['id'] for g in result['excluded_components']}, {'c2', 'c3'})
        altered=copy.deepcopy(self.data)
        for row in altered['components']:
            if row['component']=='c3':row['state']='fusion_only_not_detected'
        fusion=hmm.comparison(self.annotation,{'Sample':dict(data=altered)})
        self.assertEqual([g['id'] for g in fusion['genes']], ['c1', 'c2'])
        self.assertIn('Fusion-only', fusion['excluded_components'][0]['reasons'][0]['reason'])

    def test_missing_or_invalid_results_do_not_replace_annotation_evidence(self):
        records=[(self.root,__import__('helper_script.metahopper_report', fromlist=['RunLayout']).RunLayout(self.root,'final'),{})]
        (self.directory/'run_manifest.json').write_text('{}')
        loaded=hmm.load_results(records)
        self.assertIsNone(loaded['Sample']['data'])
        result=hmm.comparison(self.annotation,loaded)
        self.assertFalse(result['genes'])
        self.assertTrue(all(g['status']=='not assessed' for g in result['genomes']))
        self.assertIn('finished',result['genomes'][0]['annotation_note'])

    def test_cohort_contains_both_independent_views_and_saves_hmm_exports(self):
        (self.root/'final/bins/genus/summary.tsv').write_text('bin\tcompleteness_percent\nA\t55\nZero\t35\n')
        cohort=gc.build_cohort([self.root])
        self.assertEqual({item['key'] for item in cohort['comparisons']},{'A','Zero'})
        a=next(item for item in cohort['comparisons'] if item['key']=='A')
        self.assertFalse(a['data']['genes'])
        self.assertEqual(a['hmm']['matrix'][0][0]['state'],'Detected')
        out=Path(self.temp.name)/'export';gc.write_outputs(cohort,out)
        self.assertTrue((out/'gene_content_hmm.svg').is_file())
        self.assertIn('Detected',(out/'gene_content_hmm.tsv').read_text())
        self.assertEqual(len(list((out/'taxa').glob('*/pathwaygenie/gene_content.json'))),2)
        html=(out/'gene_content.html').read_text()
        for marker in ('basis-annotation','basis-hmm','export-png','export-svg'):self.assertIn(marker,html)
        self.assertEqual(json.loads((out/'gene_content.json').read_text())['comparisons'][0]['hmm']['mode'],'pathway-hmm')

    def test_positive_component_without_accepted_hit_is_not_a_detection(self):
        self.data['hits']=[]
        result=hmm.comparison(self.annotation,{'Sample':dict(data=self.data)})
        self.assertEqual(result['matrix'][0][0]['state'],'Not assessed')
        self.assertIn('disagree',result['matrix'][0][0]['evidence'])


if __name__=='__main__':unittest.main()
