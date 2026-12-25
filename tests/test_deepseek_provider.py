"""All HTTP interactions mocked; never need an API key or billable calls."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch
from urllib.error import HTTPError, URLError

from backend.services import dynamic_llm as llm, dynamic_executor as ex, agent_runtime as agent
from backend.services.execution_state import save,read_state

ENV={'GEO_LLM_PROVIDER':'deepseek','LLM_BASE_URL':'https://api.deepseek.com',
     'LLM_MODEL':'deepseek-flash','DEEPSEEK_API_KEY':'test-secret-not-a-real-key',
     'GEO_LLM_THINK':'0','GEO_DEEPSEEK_MAX_TOKENS':'4096'}
RESULT={'action':'run','language':'python','code':"with open('/work/result.txt','w') as f: f.write('ok')",'reason':'fixture'}
PLAN={'stages':[{'title':'Calculate','phase':'analysis','task':'Write result','outputs':['result.txt']}]}

class Reply:
    def __init__(self,data):self.data=data
    def __enter__(self):return self
    def __exit__(self,*args):pass
    def read(self,*args):return json.dumps(self.data).encode()

def envelope(result=RESULT,reason='stop'):
    return {'choices':[{'finish_reason':reason,'message':{'content':json.dumps(result),'reasoning_content':'private reasoning example'}}],
            'usage':{'prompt_tokens':123,'completion_tokens':456,'total_tokens':579,
                     'prompt_cache_hit_tokens':20,'prompt_cache_miss_tokens':103,
                     'completion_tokens_details':{'reasoning_tokens':12}}}

class DeepSeekTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name);self.raw=self.root/'raw.json'
        env=patch.dict('os.environ',ENV,clear=True);env.start();self.addCleanup(env.stop)
        self.opener=Mock()
        self.opener.open.return_value=Reply(envelope())
        patcher=patch.object(llm,'build_opener',return_value=self.opener)
        patcher.start();self.addCleanup(patcher.stop)
        local=patch.object(llm,'urlopen',side_effect=AssertionError('Ollama must not be called'))
        self.local=local.start();self.addCleanup(local.stop)

    def test_json_request_and_usage_preserve_repair_envelope(self):
        self.assertEqual(llm.generate('CURRENT stage: agent_01: fixture',self.raw),RESULT)
        req=self.opener.open.call_args.args[0]
        data=json.loads(req.data)
        self.assertEqual(req.full_url,'https://api.deepseek.com/chat/completions')
        self.assertEqual(req.get_header('Authorization'),'Bearer '+ENV['DEEPSEEK_API_KEY'])
        self.assertEqual(data['model'],'deepseek-flash')
        self.assertEqual(data['response_format'],{'type':'json_object'})
        self.assertEqual(data['thinking'],{'type':'disabled'})
        self.assertEqual(data['max_tokens'],4096)
        self.assertNotIn('format',data);self.assertNotIn('options',data)
        self.assertIn('schema',data['messages'][0]['content'])
        self.assertNotIn(ENV['DEEPSEEK_API_KEY'],req.data.decode())
        raw=self.raw.read_text()
        self.assertNotIn('private reasoning example',raw)
        self.assertNotIn(ENV['DEEPSEEK_API_KEY'],raw)
        self.assertEqual(agent.failed_source(self.raw),RESULT['code'])
        meta=llm.response_metadata(self.raw)
        self.assertEqual(meta['llm_provider'],'deepseek')
        self.assertEqual(meta['llm_usage']['total_tokens'],579)
        self.assertEqual(meta['llm_usage']['reasoning_tokens'],12)

    def test_thinking_low_effort_and_planning_schema(self):
        self.opener.open.return_value=Reply(envelope(PLAN))
        with patch.dict('os.environ',{'GEO_LLM_THINK':'1','GEO_DEEPSEEK_MAX_TOKENS':'8192'}):
            plan=llm.generate_plan('Agent task: Calculate data',[],'fixture',self.raw)
        self.assertEqual(plan[0]['id'],'agent_01')
        data=json.loads(self.opener.open.call_args.args[0].data)
        self.assertEqual(data['thinking'],{'type':'enabled'})
        self.assertEqual(data['reasoning_effort'],'low')
        self.assertEqual(data['max_tokens'],8192)
        self.assertNotIn('temperature',data)

    def test_invalid_output_truncation_empty_and_schema_failure(self):
        for data in (envelope(RESULT,'length'),envelope({'wrong':'fields'}),
                     {'choices':[{'finish_reason':'stop','message':{'content':'   '}}]}):
            with self.subTest(data=data):
                self.opener.open.return_value=Reply(data)
                with self.assertRaises(ValueError):
                    llm.generate('CURRENT stage: agent_01: fixture',self.raw)
                self.assertTrue(self.raw.exists())
        self.opener.open.return_value=Reply(envelope({'action':'block','language':'python','code':'','reason':'test'}))
        with self.assertRaisesRegex(ValueError,'run action'):
            llm.generate('CURRENT stage: preprocess: fixture',self.raw)

    def test_api_errors_do_not_leak_key_or_retry(self):
        for num in (401,402,429,503,302):
            with self.subTest(status=num):
                self.opener.open.side_effect=HTTPError('https://api.deepseek.com/chat/completions',num,'secret text',None,None)
                with self.assertRaises(llm.LLMConnectionError) as ctx:
                    llm.generate('fixture',self.raw)
                self.assertIn(str(num),str(ctx.exception))
                self.assertNotIn('secret text',str(ctx.exception))
                self.assertNotIn(ENV['DEEPSEEK_API_KEY'],str(ctx.exception))
        self.assertFalse(self.raw.exists())
        self.opener.open.side_effect=URLError('secret text')
        with self.assertRaisesRegex(llm.LLMConnectionError,'connection failed'):
            llm.generate('fixture',self.raw)

    def test_reject_bad_base_key_model_and_budget_before_network(self):
        for bad in ({'LLM_BASE_URL':'https://example.com'},{'LLM_BASE_URL':'http://api.deepseek.com'},
                    {'LLM_BASE_URL':'https://api.deepseek.com@evil.example'},{'DEEPSEEK_API_KEY':''},
                    {'LLM_MODEL':'deepseek-v4-pro'},{'GEO_DEEPSEEK_MAX_TOKENS':'99999999'}):
            with self.subTest(bad=bad),patch.dict('os.environ',bad):
                with self.assertRaises(llm.LLMConnectionError):llm.generate('fixture',self.raw)
        self.opener.open.assert_not_called()
        self.local.assert_not_called()

    def test_model_preflight_no_chat_generation(self):
        self.opener.open.return_value=Reply({'data':[{'id':'deepseek-flash'}]})
        self.assertEqual(llm.deepseek_preflight(),{'provider':'deepseek','model':'deepseek-flash'})
        self.assertEqual(self.opener.open.call_args.args[0].full_url,'https://api.deepseek.com/models')
        self.assertEqual(self.opener.open.call_args.args[0].get_method(),'GET')

    def test_worker_retry_and_usage(self):
        self.opener.open.side_effect=[Reply(envelope({'wrong':'fields'})),Reply(envelope())]
        src=self.root/'source';src.mkdir();(src/'data.tsv').write_text('id\tvalue\na\t2\n')
        run=self.root/'run';run.mkdir()
        obj='Agent task: Inspect table and write result.\nOutput contract: {"mode":"single_script","files":[{"name":"result.txt"}]}'
        state={'run_id':'test','accession':'','objective':obj,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        def runner(inputs,previous,script,out,log):
            self.assertEqual(script.read_text(),RESULT['code'])
            (out/'result.txt').write_text('ok')
            return 0,'ok'
        with patch.object(ex,'preflight',return_value='sha256:test'),patch.object(ex,'docker_execute',side_effect=runner):
            ex.LOCK.acquire();ex.worker(run,state,src,{}, {})
        state=read_state(run)
        self.assertEqual(state['status'],'executed_unvalidated',state.get('error'))
        attempts=[s for s in state['steps'] if s['stage']=='agent_01']
        self.assertEqual([s['status'] for s in attempts],['retryable_error','passed_execution'])
        self.assertTrue(all(s['llm_usage']['total_tokens']==579 for s in attempts))

    def test_worker_out_of_credit_reports_infrastructure(self):
        self.opener.open.side_effect=HTTPError('https://api.deepseek.com/chat/completions',402,'payment required',None,None)
        src=self.root/'source';src.mkdir();(src/'data.tsv').write_text('id\tvalue\na\t2\n')
        run=self.root/'run';run.mkdir()
        obj='Agent task: Inspect table and write result.\nOutput contract: {"mode":"single_script","files":[{"name":"result.txt"}]}'
        state={'run_id':'test','accession':'','objective':obj,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        with patch.object(ex,'preflight',return_value='sha256:test'),patch.object(ex,'docker_execute') as docker:
            ex.LOCK.acquire();ex.worker(run,state,src,{}, {})
            docker.assert_not_called()
        state=read_state(run)
        self.assertEqual(state['status'],'infrastructure_error')
        self.assertIn('balance',state['error'])
        self.assertEqual(self.opener.open.call_count,1)
