"""Summary evidence, provider protocol and opt-in regressions with no paid APIs."""
import argparse
import contextlib
import io
import csv
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
import os
from pathlib import Path
import tempfile
import threading
import unittest
from unittest.mock import patch

import MetaHopper as pipeline
import metahopper_ai_summary as summary
from pathway_test_fixture import fixture, write_csv


class SummaryTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
        self.pathways=fixture(self.root)
        (self.root/'run.json').write_text(json.dumps(dict(version='test',status='completed',arguments={'read1':'/private/patient_R1.fastq.gz'},config={'secret':'DO_NOT_SEND'})))
        rows=[]
        for name,c,t in [('A',96,2),('Zero',99,''),('Failed',40,1),('Stale',97,12)]:
            rows.append(dict(bin=name,num_contigs=1,total_length_bp=9,N50=9,GC_percent=20,completeness_percent=c,contamination_percent=t))
        write_csv(self.root/'final/bins/genus/summary.tsv',rows,list(rows[0]))
        # write_csv is CSV; MetaHopper bin summaries are TSV.
        with (self.root/'final/bins/genus/summary.tsv').open('w',newline='') as handle:
            w=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
        self.settings=summary.load_settings(config={'model':'test-model'})

    def tearDown(self):
        self.temp.cleanup()

    def evidence(self):
        return summary.build_evidence(self.root,self.settings)[0]

    def claims(self,evidence=None):
        return dict(observations=[dict(text='Review the saved bin estimates.',evidence_ids=['run'])],interpretations=[],cautions=[],next_steps=[])

    def test_quality_categories_require_both_scores_and_preserve_missing(self):
        rows={r['bin']:r for r in self.evidence()['facts'] if r['kind']=='bin'}
        self.assertEqual(rows['A']['quality_category'],'near_complete_marker_estimate')
        self.assertEqual(rows['Zero']['quality_category'],'not_assessed')
        self.assertIsNone(rows['Zero']['metrics']['contamination_percent'])
        self.assertEqual(rows['Stale']['quality_category'],'elevated_contamination')
        self.assertEqual(rows['Failed']['quality_category'],'below_completeness_threshold')

    def test_payload_excludes_sequences_absolute_paths_and_pipeline_config(self):
        evidence=self.evidence();payload=summary.canonical(evidence)
        for secret in ('ATGAAATAA','MK*','/private','DO_NOT_SEND',str(self.root)):
            self.assertNotIn(secret,payload)
        self.assertEqual(evidence['sample'],'sample')
        self.assertEqual({r['rank'] for r in evidence['facts'] if r['kind']=='bin'},{'genus'})

    def test_stale_failed_and_unassayed_cannot_complete_union(self):
        evidence=self.evidence();facts=evidence['facts']
        stale=next(r for r in facts if r['kind']=='pathway_bin' and r['bin_id']=='Stale')
        self.assertIsNone(stale['panel_percent']);self.assertEqual(stale['source_state'],'stale_input')
        union=next(r for r in facts if r['kind']=='pathway_union')
        self.assertEqual(union['state'],'supported_within_bin')
        self.assertEqual(union['bins_with_complete_panel'],['A'])
        self.assertEqual(union['route_union_state'],'unresolved_unmeasured_steps')
        self.assertEqual(union['unmeasured_route_components'],['c3'])
        self.assertNotIn('c3',union['scored_components'])
        self.assertEqual(union['component_contributors']['c1'],['A'])
        self.assertNotIn('supported_selected_route',summary.canonical(union))

    def test_partitioned_panel_requires_complementary_successful_bins(self):
        definitions=[dict(pathway='p',component=c,in_heatmap_denominator='1',assay_scope='targeted') for c in ['a','b','c']]
        data=dict(bins=[dict(bin_id=b,status='ok',source_state='current') for b in ['X','Y']],definitions=definitions,
                  components=[dict(bin_id=b,component=c,state='detected',value='1') for b,c in [('X','a'),('X','b'),('Y','c')]])
        row=summary.partitioned_panels(data)[0]
        self.assertEqual(row['state'],'candidate_partitioned_panel')
        self.assertEqual(row['component_contributors']['c'],['Y'])
        for definition in data['definitions']: definition['in_route_definition']='1'
        self.assertEqual(summary.partitioned_panels(data)[0]['route_union_state'],'candidate_partitioned_selected_route')
        data['bins'][1]['source_state']='stale_input'
        self.assertEqual(summary.partitioned_panels(data)[0]['state'],'partial_combined_panel')

    def test_prepare_only_never_contacts_model_and_writes_safe_reports(self):
        with patch.object(summary,'model_call',side_effect=AssertionError('network')):
            result=summary.summarize_run(self.root,self.settings,prepare_only=True)
        self.assertEqual(result['status'],'prepared')
        out=Path(result['directory'])
        self.assertTrue((out/'summary.html').is_file())
        self.assertIn('<table>',(out/'summary.html').read_text())
        self.assertIn('Unmeasured route steps',(out/'summary.md').read_text())
        self.assertNotIn(str(self.root),(out/'evidence.json').read_text())

    def test_cache_reuses_only_success_with_same_inputs_and_intact_outputs(self):
        with patch.object(summary,'model_call',return_value=(self.claims(),{})) as model:
            first=summary.summarize_run(self.root,self.settings)
            self.assertFalse(first['cached'])
            self.assertTrue(summary.summarize_run(self.root,self.settings)['cached'])
            self.assertEqual(model.call_count,1)
            (Path(first['directory'])/'summary.md').write_text('damaged')
            summary.summarize_run(self.root,self.settings)
            self.assertEqual(model.call_count,2)
            target=self.root/'final/bins/genus/A.fasta';target.write_text('>A_contig\nATGAAATAG\n')
            changed=summary.summarize_run(self.root,self.settings)
            self.assertEqual(model.call_count,3)
            self.assertNotEqual(first['fingerprint'],changed['fingerprint'])
            new=dict(self.settings,model='another-model')
            summary.summarize_run(self.root,new)
            self.assertEqual(model.call_count,4)

    def test_failure_keeps_deterministic_summary_and_does_not_claim_completion(self):
        with patch.object(summary,'model_call',side_effect=ValueError('sensitive provider error')):
            result=summary.summarize_run(self.root,self.settings)
        self.assertEqual(result['status'],'failed')
        self.assertIsNone(result['interpretation'])
        self.assertNotIn('sensitive provider error',summary.canonical(result))
        self.assertTrue((Path(result['directory'])/'summary.html').is_file())

    def test_unknown_citations_and_invalid_response_are_rejected(self):
        value=self.claims();value['observations'][0]['evidence_ids']=['fake-bin']
        with self.assertRaises(ValueError):summary.validate_interpretation(json.dumps(value),self.evidence())
        with self.assertRaises(ValueError):summary.validate_interpretation('```json\n{}\n```',self.evidence())
        value=self.claims();value['observations'][0]['text']='<script>alert(1)</script>'
        parsed=summary.validate_interpretation(json.dumps(value),self.evidence())
        _,page=summary.render_reports(self.evidence(),parsed,'completed')
        self.assertNotIn('<script>',page);self.assertIn('&lt;script&gt;',page)

    def test_config_secrets_urls_limits_and_key_preflight(self):
        for cfg in [{'api_key':'secret'},{'base_url':'https://user:pass@example.com'},
                    {'base_url':'http://example.com/v1'},{'base_url':'https://example.com/?key=secret'},
                    {'max_input_chars':0},{'timeout_seconds':True},{'min_completeness':101}]:
            with self.assertRaises(ValueError):summary.load_settings(config=cfg)
        local=summary.load_settings(config=dict(base_url='http://127.0.0.1:1234/v1',allow_http_localhost=True,api_key_env=None,model='local'))
        summary.preflight(local)
        with patch.dict(os.environ,{},clear=True):
            with self.assertRaisesRegex(ValueError,'environment variable'):summary.preflight(self.settings)
        with self.assertRaisesRegex(ValueError,'Nothing was sent'):
            summary.request_body(dict(self.settings,max_input_chars=2),self.evidence())

    def test_protocol_payloads_and_responses_against_local_http_stub(self):
        requests=[];owner=self
        class Handler(BaseHTTPRequestHandler):
            def do_POST(self):
                body=json.loads(self.rfile.read(int(self.headers['Content-Length'])))
                requests.append((self.path,dict(self.headers),body))
                text=json.dumps(owner.claims())
                if self.path.endswith('/responses'):
                    data=dict(status='completed',output=[dict(type='message',content=[dict(type='output_text',text=text)])],usage={'input_tokens':10})
                elif self.path.endswith('/messages'):
                    data=dict(stop_reason='end_turn',content=[dict(type='text',text=text)])
                else:
                    data=dict(choices=[dict(finish_reason='stop',message={'content':text})])
                data['model']='stub';raw=json.dumps(data).encode();self.send_response(200);self.end_headers();self.wfile.write(raw)
            def log_message(self,*args):pass
        server=HTTPServer(('127.0.0.1',0),Handler);thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
        try:
            for provider in sorted(summary.PROVIDERS):
                settings=summary.load_settings(config=dict(provider=provider,model='test',base_url=f'http://127.0.0.1:{server.server_port}/v1',allow_http_localhost=True,api_key_env='TEST_MODEL_KEY'))
                with patch.dict(os.environ,TEST_MODEL_KEY='test-secret'):
                    claims,meta=summary.model_call(settings,self.evidence())
                self.assertTrue(claims['observations']);self.assertEqual(meta['model'],'stub')
            self.assertEqual(len(requests),3)
            for path,headers,body in requests:
                self.assertNotIn('test-secret',summary.canonical(body))
                self.assertEqual(body['model'],'test')
                if path.endswith('/responses'):self.assertFalse(body['store'])
        finally:
            server.shutdown();server.server_close();thread.join()

    def test_provider_truncation_malformed_envelopes_and_redirects_fail_cleanly(self):
        cases=[('openai_responses',{'status':'incomplete'}),('openai_responses',[]),
               ('openai_responses',{'status':'completed','output':['bad']}),
               ('openai_chat',{'choices':[{'finish_reason':'length'}]}),
               ('openai_chat',{'choices':[{'finish_reason':'stop','message':'bad'}]}),
               ('anthropic',{'stop_reason':'max_tokens','content':[]})]
        for provider,data in cases:
            settings=dict(self.settings,provider=provider)
            with patch.dict(os.environ,OPENAI_API_KEY='stub'),patch.object(summary.urllib.request,'build_opener') as opener:
                opener.return_value.open.return_value.__enter__.return_value.read.return_value=json.dumps(data).encode()
                with self.assertRaises(ValueError):summary.model_call(settings,self.evidence())
        with self.assertRaisesRegex(ValueError,'redirects'):
            summary.NoRedirect().redirect_request(None,None,None,None,None,None)

    def test_external_symlinks_are_rejected(self):
        with tempfile.TemporaryDirectory() as outside:
            path=Path(outside)/'data.fasta';path.write_text('>secret\nACGT\n')
            (self.root/'final/bins/genus/External.fasta').symlink_to(path)
            with self.assertRaisesRegex(ValueError,'outside'):self.evidence()

    def test_pipeline_stage_is_opt_in_and_failure_is_a_warning(self):
        ck=unittest.mock.Mock();warnings=[]
        with patch.object(summary,'summarize_run') as model:
            pipeline.stage_ai_summary(argparse.Namespace(ai_summary=False),{},self.root,ck,warnings)
            model.assert_not_called();ck.skip.assert_called_once()
        args=argparse.Namespace(ai_summary=True,ai_summary_config=None,ai_summary_rank='genus')
        with patch.object(summary,'summarize_run',return_value={'status':'failed','error':'test failure'}):
            pipeline.stage_ai_summary(args,{'ai_summary':{'model':'test'}},self.root,ck,warnings)
        self.assertTrue(warnings);ck.fail.assert_called_once()
        parsed=pipeline.parse_args(['-1','reads.fq','-o','run','-c','config','--ai-summary'])
        self.assertTrue(parsed.ai_summary)
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):pipeline.parse_args(['-1','reads.fq','-o','run','-c','config','--ai-summary-config','ai.json'])


if __name__=='__main__':unittest.main()
