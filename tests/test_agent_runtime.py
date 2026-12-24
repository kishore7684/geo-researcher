import json
import gzip
import tempfile
import unittest
from urllib.error import URLError, HTTPError
from pathlib import Path
from unittest.mock import patch

from backend.services import agent_runtime as agent
from backend.services import dynamic_executor as ex
from backend.services import dependency_manager as dep
from backend.services import research_bundle
from backend.services.dynamic_llm import build_prompt, build_agent_prompt, generate_plan, SYSTEM, MAX_PROMPT_BYTES, OllamaConnectionError
from backend.services.execution_state import save, read_state
from backend.services.workspace_objective import route
from backend.services.dataset_inspector import inspect_file
from test_dynamic_v2 import response

OBJ='Agent task: Inspect the table, calculate a mean and write a short report.'
RAW_PLAN={'stages':[
    {'title':'Inspect data','phase':'preprocess','task':'Read inventory and save inspected values','outputs':['data.tsv']},
    {'title':'Calculate metric','phase':'analysis','task':'Compute actual mean from prepared data','outputs':['mean.txt']},
    {'title':'Document','phase':'report','task':'Describe results using mean.txt','outputs':['report.txt']}]}

class AgentTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.inputs=self.root/'inputs';self.inputs.mkdir()
        (self.inputs/'values.tsv').write_text('id\tvalue\na\t2\nb\t4\n')
        self.inventory=[{'name':'values.tsv','bytes':18}]
        self.plan=agent.validate_plan(RAW_PLAN)

    def test_plan_schema_and_paths(self):
        self.assertEqual([p['id'] for p in self.plan],['agent_01','agent_02','agent_03'])
        self.assertEqual(route(OBJ)['kind'],'agent')
        self.assertTrue(route('Agent task: run DESeq2 on unknown replicates')['blocked'])
        for bad in ('../secret','/secret','CON.txt','a/b','a\\b','a..b','foo.'):
            s=dict(RAW_PLAN['stages'][0],outputs=[bad])
            with self.assertRaises(ValueError):agent.validate_plan({'stages':[s]})
        with self.assertRaises(ValueError):agent.validate_plan({'stages':list(reversed(RAW_PLAN['stages']))})
        with self.assertRaises(ValueError):agent.validate_plan({'stages':[dict(RAW_PLAN['stages'][0],task='x'*651)]})
        with self.assertRaises(ValueError):agent.validate_plan({'stages':[RAW_PLAN['stages'][0]]*7})

    def test_plan_normalizes_only_safe_work_root_aliases(self):
        stage=dict(RAW_PLAN['stages'][0],outputs=['/work/sample_qc.tsv','./sample_qc.tsv','sample_qc.tsv','report.txt'])
        self.assertEqual(agent.validate_plan({'stages':[stage]})[0]['outputs'],['sample_qc.tsv','report.txt'])
        for bad in ('/work/../secret','/work/sub/x.tsv','/inputs/x.tsv','/work//x.tsv','/work/CON.txt','/work/a..b','./../x.tsv','C:\\work\\x.tsv','/work/','foo\x00.tsv'):
            with self.subTest(bad=bad),self.assertRaisesRegex(ValueError,'Stage 1: invalid output'):
                agent.validate_plan({'stages':[dict(stage,outputs=[bad])]})
        with self.assertRaisesRegex(ValueError,'collide ignoring case'):
            agent.validate_plan({'stages':[dict(stage,outputs=['/work/A.tsv','a.tsv'])]})

    def test_ollama_connection_error_distinct_from_bad_plan(self):
        for error in (URLError(ConnectionRefusedError(111,'Connection refused')),TimeoutError('timed out'),HTTPError('http://127.0.0.1:11434/api/chat',404,'Not found',None,None)):
            with self.subTest(error=error),patch('backend.services.dynamic_llm.urlopen',side_effect=error),patch.dict('os.environ',{'LLM_BASE_URL':'http://127.0.0.1:11434/v1'}):
                with self.assertRaises(OllamaConnectionError):
                    generate_plan(OBJ,self.inventory,'Observed table',self.root/'raw.json')

    def test_planning_connection_error_is_infrastructure_failure(self):
        run=self.root/'run';run.mkdir()
        state={'run_id':'test','accession':'','objective':OBJ,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        with patch.object(ex,'generate_plan',side_effect=OllamaConnectionError('Ollama unavailable')),patch.object(ex,'preflight',return_value='sha256:test'),patch.object(ex,'generate') as generate:
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{})
        state=read_state(run)
        self.assertEqual(state['status'],'infrastructure_error')
        self.assertEqual(state['agent_plan_attempts'][0]['status'],'infrastructure_error')
        self.assertIn('Ollama unavailable',state['error'])
        generate.assert_not_called()

    def test_planning_retries_receive_specific_error_before_execution(self):
        run=self.root/'run';run.mkdir()
        state={'run_id':'test','accession':'','objective':OBJ,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        failures=[]
        def plan(objective,inventory,summary,path,feedback):
            failures.append(feedback)
            if len(failures)<3:
                return agent.validate_plan({'stages':[dict(RAW_PLAN['stages'][0],outputs=['/inputs/x.tsv'])]})
            return agent.validate_plan({'stages':[dict(RAW_PLAN['stages'][0],outputs=['/work/data.tsv'])]})
        def runner(inputs,previous,script,out,log):
            (out/'data.tsv').write_text('id,value\na,2\n')
            return 0,'ok'
        with patch.object(ex,'generate_plan',side_effect=plan),patch.object(ex,'generate',return_value=response('print("fixture")')),patch.object(ex,'docker_execute',side_effect=runner),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{})
        state=read_state(run)
        self.assertEqual(state['status'],'executed_unvalidated',state.get('error'))
        self.assertEqual(len(failures),3)
        self.assertIn('/inputs/x.tsv',failures[1])
        self.assertEqual(state['agent_plan'][0]['outputs'],['data.tsv'])

    def test_plan_ollama_native_schema(self):
        class Reply:
            def __enter__(self):return self
            def __exit__(self,*args):pass
            def read(self,*args):return json.dumps({'message':{'content':json.dumps(RAW_PLAN)},'done_reason':'stop'}).encode()
        with patch('backend.services.dynamic_llm.urlopen',return_value=Reply()) as mock:
            result=generate_plan(OBJ,self.inventory,'Observed table',self.root/'raw.json')
            payload=json.loads(mock.call_args.args[0].data)
        self.assertEqual(result,self.plan)
        self.assertEqual(payload['format'],agent.PLAN_SCHEMA)
        self.assertIn('values.tsv',payload['messages'][1]['content'])

    def test_repair_context_both_routes(self):
        failed='import pandas as pd\nframe=pd.read_csv("/inputs/values.tsv")\nframe["bad_column"]\n'
        feedback='Script exit 1: Traceback\nKeyError: bad_column'
        p=build_prompt('analysis: compute a mean','mean',{},self.inventory,[],feedback,'Observed fields id,value',repair={'code':failed})
        self.assertIn('FAILED SOURCE',p);self.assertIn('frame["bad_column"]',p);self.assertIn('KeyError',p)
        self.assertLessEqual(len((SYSTEM+p).encode()),MAX_PROMPT_BYTES)
        p=build_agent_prompt('agent_02',self.plan[1],OBJ,self.inventory,[],feedback,'Observed fields id,value','Approved packages',{'code':failed})
        self.assertIn('mean.txt',p);self.assertIn(failed,p);self.assertIn('KeyError',p)
        self.assertLessEqual(len((SYSTEM+p).encode()),agent.MAX_AGENT_PROMPT_BYTES)
        raw=self.root/'raw.json'
        raw.write_text(json.dumps({'message':{'content':json.dumps(response('bad syntax !!!'))}}))
        self.assertEqual(agent.failed_source(raw),'bad syntax !!!')

    def test_unknown_dependency_diagnostics(self):
        m=agent.missing_dependency("ModuleNotFoundError: No module named 'new_bio_package'")
        self.assertEqual(m['import'],'new_bio_package')
        self.assertEqual(m['language'],'python')
        self.assertEqual(dep.error_profile("ImportError: Missing optional dependency 'pyarrow'."),{'columnar'})
        self.assertEqual(dep.error_profile("ModuleNotFoundError: No module named 'not_registered'"),set())
        self.assertEqual(agent.classify_error("Script exit 1: ModuleNotFoundError: No module named 'x'"),'missing_dependency')

    def test_config_extension_wheels_only(self):
        path=self.root/'profiles.json'
        cfg={'example':{'label':'A vetted tool','python':['example-tool==1.2.3'],'imports':['example_tool'],'smoke':['example_tool'],'r':[]}}
        path.write_text(json.dumps(cfg))
        extra=dep.load_local_profiles(path)
        with patch.dict(dep.PROFILES,extra):
            self.assertEqual(dep.required_profiles('from example_tool import task','python'),{'example'})
            self.assertIn("'example-tool==1.2.3'",dep.dockerfile('geo-dynamic:0.1','sha256:base',['example']))
            self.assertTrue(any(p['id']=='example' for p in dep.catalog()))
            with self.assertRaises(dep.DependencyApprovalRequired):
                dep.DependencyManager('geo-dynamic:0.1','sha256:base',[],self.root).ensure({'example'})
        for bad in ('example-tool','--index-url https://evil.invalid','git+https://example.invalid/x','example-tool==1.0;evil','example-tool==1.0\nRUN evil'):
            cfg['example']['python']=[bad];path.write_text(json.dumps(cfg))
            with self.subTest(bad=bad),self.assertRaises(ValueError):dep.load_local_profiles(path)

    def test_feather_preview_without_deserializing(self):
        path=self.inputs/'table.feather';path.write_bytes(b'ARROW1fake')
        result=inspect_file(path)
        self.assertTrue(result['signature_valid']);self.assertIn('Columnar',result['format'])
        self.assertIn(path,ex.candidates(self.inputs))
        path=self.inputs/'table.parquet';path.write_bytes(b'not parquet')
        self.assertFalse(inspect_file(path)['signature_valid'])

    def worker(self,gen,runner,plan=None):
        run=self.root/'run';run.mkdir()
        state={'run_id':'test','accession':'','objective':OBJ,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        with patch.object(ex,'generate_plan',return_value=self.plan if plan is None else plan),patch.object(ex,'generate',side_effect=gen),patch.object(ex,'docker_execute',side_effect=runner),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{})
        return run,read_state(run)

    def test_flexible_worker_five_attempts_and_export(self):
        n={};prompts=[]
        def gen(prompt,raw):
            stage=prompt.split(':',2)[1].strip()
            n[stage]=n.get(stage,0)+1;prompts.append(prompt)
            return response('print("fixture attempt '+str(n[stage])+'")')
        def runner(inputs,previous,script,out,log):
            stage=script.stem
            if stage=='agent_01':
                if n[stage]<5:
                    self.assertFalse((previous/'agent_01').exists())
                    return 1,'Traceback: ValueError: fix test script'
                (out/'data.tsv').write_text('id\tvalue\na\t2\nb\t4\n')
            elif stage=='agent_02':
                self.assertTrue((previous/'agent_01'/'data.tsv').is_file())
                (out/'mean.txt').write_text('3')
            else:
                self.assertTrue((previous/'agent_02'/'mean.txt').is_file())
                (out/'report.txt').write_text('mean is 3')
            return 0,'ok'
        run,state=self.worker(gen,runner)
        self.assertEqual(state['status'],'executed_unvalidated',state.get('error'))
        self.assertEqual(state['completed'],4)
        self.assertEqual(n['agent_01'],5)
        self.assertIn('FAILED SOURCE',prompts[1])
        self.assertIn('fixture attempt 1',prompts[1])
        self.assertIn('fix test script',prompts[1])
        self.assertIn('/previous/agent_01/data.tsv',prompts[5])
        self.assertTrue(research_bundle.build(run,state,'dynamic',False,False))

    def test_observed_reader_hints_for_gzip_and_csv(self):
        path=self.inputs/'counts.tsv.gz'
        with gzip.open(path,'wt',encoding='utf-8') as f:
            f.write('Gene\tSample-A\nA\t3\n')
        cp=self.inputs/'values.csv'
        cp.write_text('gene,value\nA,3\n')
        inv=[inspect_file(path),inspect_file(cp)]
        hints=agent.input_reading_hints(inv)
        self.assertIn("sep='\\t'",hints)
        self.assertIn("compression='gzip'",hints)
        self.assertIn("sep=','",hints)
        self.assertIn('Sample-A',hints)
        p=build_agent_prompt('agent_01',self.plan[0],OBJ,inv,[],'','summary','Approved packages')
        self.assertIn("sep='\\t'",p)
        self.assertIn('counts.tsv.gz',p)
        self.assertIn("sep='\\t'",agent.plan_prompt(OBJ,inv,'summary'))
        malformed=dict(inv[0],matrix_preview=dict(inv[0]['matrix_preview'],field_counts=[2,3]))
        self.assertEqual(agent.input_reading_hints([malformed]),'')

    def test_first_attempt_parser_abstention_can_recover(self):
        one=self.plan[:1]
        prompts=[]
        def gen(prompt,raw):
            prompts.append(prompt)
            if len(prompts)==1:
                return {'action':'block','language':'python','code':'','reason':'Failed to read gzipped input file due to incorrect separator in pd.read_csv. The separator argument should not contain spaces.'}
            return response('print("corrected fixture")')
        def runner(inputs,previous,script,out,log):
            (out/'data.tsv').write_text('id\tvalue\na\t2\n')
            return 0,'ok'
        _,state=self.worker(gen,runner,one)
        self.assertEqual(state['status'],'executed_unvalidated',state.get('error'))
        self.assertEqual(len(prompts),2)
        self.assertIn('incorrect separator',prompts[1])
        self.assertIn('No failed script execution',prompts[1])
        self.assertEqual(state['steps'][1]['error_category'],'model_abstention')

    def test_refusal_after_runtime_error_preserves_source_and_evidence(self):
        one=self.plan[:1]; prompts=[]
        def gen(prompt,raw):
            prompts.append(prompt)
            if len(prompts)==2:
                return {'action':'block','language':'python','code':'','reason':'Cannot parse file'}
            return response('print("attempt '+str(len(prompts))+'")')
        def runner(inputs,previous,script,out,log):
            if len(prompts)==1:return 1,'Traceback: ParserError: inconsistent delimiter'
            (out/'data.tsv').write_text('id\tvalue\na\t2\n')
            return 0,'ok'
        _,state=self.worker(gen,runner,one)
        self.assertEqual(state['status'],'executed_unvalidated',state.get('error'))
        self.assertIn('inconsistent delimiter',prompts[2])
        self.assertIn('FAILED SOURCE',prompts[2])
        self.assertIn('attempt 1',prompts[2])

    def test_persistent_missing_prerequisite_does_not_execute(self):
        one=self.plan[:1]
        def gen(*args):
            return {'action':'block','language':'python','code':'','reason':'Reviewed experimental design missing'}
        def runner(*args):self.fail('Abstention must never execute an empty or invented script')
        _,state=self.worker(gen,runner,one)
        self.assertEqual(state['status'],'failed')
        self.assertEqual(state['completed'],1)
        self.assertEqual(len([s for s in state['steps'] if s['stage']=='agent_01']),agent.MAX_ATTEMPTS)
        self.assertIn('Reviewed experimental design missing',state['error'])
        self.assertIn('not proof that data are unsuitable',state['error'])

    def test_persistent_missing_output_does_not_advance(self):
        def gen(*args):return response('print("fixture")')
        def runner(inputs,previous,script,out,log):
            self.assertEqual(script.stem,'agent_01')
            (out/'wrong.txt').write_text('wrong')
            return 0,'ok'
        run,state=self.worker(gen,runner)
        self.assertEqual(state['status'],'failed')
        self.assertEqual(state['completed'],1)
        self.assertEqual(len([s for s in state['steps'] if s['stage']=='agent_01']),agent.MAX_ATTEMPTS)
        self.assertIn('Required planned artifact',state['error'])

    def test_missing_import_visible_to_retry_and_user(self):
        prompts=[]
        def gen(prompt,raw):
            prompts.append(prompt)
            return response('import new_bio_package')
        def runner(*args):return 1,"Traceback: ModuleNotFoundError: No module named 'new_bio_package'"
        _,state=self.worker(gen,runner)
        self.assertEqual(state['status'],'failed')
        self.assertEqual(state['dependency_request']['import'],'new_bio_package')
        self.assertIn('Missing package mapping',prompts[1])
        self.assertIn('import new_bio_package',prompts[1])
        self.assertEqual(state['steps'][1]['error_category'],'missing_dependency')

if __name__=='__main__':unittest.main()
