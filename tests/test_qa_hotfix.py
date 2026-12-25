import json
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

from backend.services import dynamic_llm, execution_state as es
import test_dynamic_v2 as fixtures

def sharing_error(code):
    exc=PermissionError('simulated transient Windows file-sharing error')
    exc.winerror=code
    return exc

class StateFileTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.path=self.root/'state.json'
        es.write_json(self.path,{'revision':0})

    def test_replacement_sharing_retried(self):
        original=Path.replace
        attempts=[]
        def replace(src,dst):
            attempts.append(src)
            if len(attempts)<=3:
                raise sharing_error([5,32,33][len(attempts)-1])
            return original(src,dst)
        with patch.object(Path,'replace',autospec=True,side_effect=replace),patch.object(es.time,'sleep') as wait:
            es.write_json(self.path,{'revision':1})
        self.assertEqual(es.read_state(self.root),{'revision':1})
        self.assertEqual(len(attempts),4)
        self.assertEqual(len(set(attempts)),1)
        self.assertEqual(wait.call_count,3)
        self.assertEqual(list(self.root.glob('*.tmp')),[])

    def test_permanent_winerror_preserves_previous_state(self):
        with patch.object(Path,'replace',side_effect=sharing_error(5)) as replace,patch.object(es.time,'sleep'):
            with self.assertRaises(PermissionError):
                es.write_json(self.path,{'revision':1})
        self.assertEqual(replace.call_count,len(es._RETRY_DELAYS)+1)
        self.assertEqual(es.read_state(self.root),{'revision':0})
        self.assertEqual(list(self.root.glob('*.tmp')),[])

    def test_nonsharing_error_not_retried(self):
        with patch.object(Path,'replace',side_effect=OSError('disk error')) as replace,patch.object(es.time,'sleep') as wait:
            with self.assertRaises(OSError):es.write_json(self.path,{'revision':1})
        self.assertEqual(replace.call_count,1)
        wait.assert_not_called()
        self.assertEqual(es.read_state(self.root),{'revision':0})
        self.assertEqual(list(self.root.glob('*.tmp')),[])

    def test_reader_sharing_retry(self):
        original=Path.read_text
        calls=[]
        def read(path,*a,**kw):
            calls.append(path)
            if len(calls)==1:raise sharing_error(32)
            return original(path,*a,**kw)
        with patch.object(Path,'read_text',autospec=True,side_effect=read),patch.object(es.time,'sleep') as wait:
            self.assertEqual(es.read_state(self.root),{'revision':0})
        self.assertEqual(wait.call_count,1)

    def test_concurrent_readers_get_valid_snapshots(self):
        es.write_json(self.path,{'revision':0,'data':'0'*4000})
        def write():
            for i in range(1,41):es.write_json(self.path,{'revision':i,'data':str(i)*4000})
        def read():
            for _ in range(80):
                state=es.read_state(self.root)
                self.assertEqual(state['data'],str(state['revision'])*4000)
        with ThreadPoolExecutor(max_workers=4) as pool:
            tasks=[pool.submit(write)]+[pool.submit(read) for _ in range(3)]
            for task in tasks:task.result()
        self.assertEqual(es.read_state(self.root)['revision'],40)

class ReportTests(unittest.TestCase):
    setUp=fixtures.DynamicTests.setUp
    tearDown=fixtures.DynamicTests.tearDown
    worker=fixtures.DynamicTests.worker

    def runner(self,inputs,prev,script,out,log):
        if script.stem=='report':
            self.assertTrue((prev/'analysis'/'result.txt').is_file())
        (out/'result.txt').write_text(script.stem,encoding='utf-8')
        return 0,'ok'

    def test_false_report_block_retried(self):
        calls=[]
        def generate(prompt,raw):
            calls.append(prompt)
            if prompt.startswith('CURRENT stage: report:') and len(calls)==3:
                return {'action':'block','language':'python','code':'','reason':'No inference or analysis to report; only preprocessing and reporting tasks are required.'}
            return fixtures.response()
        run,state,n=self.worker(generate,self.runner)
        self.assertEqual(state['status'],'executed_unvalidated')
        self.assertEqual(n,4)
        self.assertEqual(state['completed'],4)
        self.assertIn('No new inference is required',calls[3])
        self.assertTrue((run/'previous'/'report'/'result.txt').is_file())
        attempts=[s for s in state['steps'] if s['stage']=='report']
        self.assertEqual([s['status'] for s in attempts],['retryable_error','passed_execution'])

    def test_persistent_report_failure_not_success(self):
        def generate(prompt,raw):
            if prompt.startswith('CURRENT stage: report:'):
                return {'action':'block','language':'python','code':'','reason':'report unavailable'}
            return fixtures.response()
        run,state,n=self.worker(generate,self.runner)
        self.assertEqual(n,5)
        self.assertEqual(state['status'],'failed')
        self.assertEqual(state['completed'],3)
        self.assertFalse((run/'previous'/'report').exists())
        self.assertTrue((run/'previous'/'analysis'/'result.txt').exists())

    def test_analysis_legitimate_block_unchanged(self):
        def generate(prompt,raw):
            if prompt.startswith('CURRENT stage: analysis:'):
                return {'action':'block','language':'python','code':'','reason':'missing biological replicates'}
            return fixtures.response()
        _,state,n=self.worker(generate,self.runner)
        self.assertEqual(n,2)
        self.assertEqual(state['status'],'blocked')

    def test_stage_specific_native_schema(self):
        class Reply:
            def __enter__(self):return self
            def __exit__(self,*args):pass
            def read(self,*args):
                return json.dumps({'message':{'content':json.dumps(fixtures.response())},'done_reason':'stop'}).encode()
        with patch.object(dynamic_llm,'urlopen',return_value=Reply()) as request,patch.dict('os.environ',{'GEO_LLM_PROVIDER':'ollama','GEO_LLM_CONTEXT_TOKENS':'6144','LLM_BASE_URL':'http://localhost:11434/v1','LLM_MODEL':'phi4-mini:latest'}):
            for stage,actions in [('preprocess',['run']),('analysis',['run','block']),('report',['run'])]:
                with self.subTest(stage=stage):
                    dynamic_llm.generate('CURRENT stage: '+stage+': smoke',self.root/'raw.json')
                    payload=json.loads(request.call_args.args[0].data)
                    self.assertEqual(payload['format']['properties']['action']['enum'],actions)
        self.assertEqual(dynamic_llm.SCHEMA['properties']['action']['enum'],['run','block'])
