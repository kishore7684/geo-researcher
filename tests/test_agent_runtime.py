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
        env=patch.dict('os.environ',{'GEO_LLM_PROVIDER':'ollama','LLM_BASE_URL':'http://localhost:11434/v1','LLM_MODEL':'phi4-mini:latest','GEO_LLM_CONTEXT_TOKENS':'6144'})
        env.start();self.addCleanup(env.stop)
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

    def test_output_contract_validates_and_binds_final_names(self):
        c={'files':[{'name':'expected.tsv','table':{'columns':['id','value'],'rows':2,'key':'id','keys':['a','b']}}]}
        objective=OBJ+'\nOutput contract: '+json.dumps(c)
        self.assertEqual(agent.task_text(objective),agent.task_text(OBJ))
        self.assertEqual(agent.parse_output_contract(objective),c)
        plan=agent.bind_output_contract(self.plan,c)
        self.assertEqual(plan[0]['outputs'],['data.tsv'])
        self.assertEqual(plan[-1]['planner_outputs'],['report.txt'])
        self.assertEqual(plan[-1]['outputs'],['expected.tsv'])
        self.assertEqual(self.plan[-1]['outputs'],['report.txt'])
        p=build_agent_prompt('agent_03',plan[-1],objective,self.inventory,[],'','summary','Approved packages')
        self.assertIn('USER FINAL OUTPUT CONTRACT',p)
        self.assertIn('expected.tsv',p)
        self.assertIn('override conflicting planner filenames',p)
        self.assertEqual(agent.parse_output_contract(OBJ),None)
        for bad in ({'files':[{'name':'../x'}]}, {'files':[{'name':'a.tsv','table':{'columns':['id'],'key':'id'}}]},
                    {'files':[{'name':'a.tsv','table':{'columns':['id'],'rows':1,'key':'id','keys':['a','b']}}]},
                    {'files':[{'name':'a.tsv','table':{'columns':['id','id']}}]}):
            with self.subTest(bad=bad),self.assertRaises(ValueError):
                agent.parse_output_contract(OBJ+'\nOutput contract: '+json.dumps(bad))

    def test_output_contract_rejects_wrong_axis_and_duplicates(self):
        out=self.root/'out';out.mkdir()
        f=out/'qc.tsv'
        c={'files':[{'name':'qc.tsv','table':{'columns':['sample_id','value'],'rows':2,'key':'sample_id','keys':['sample-A','sample-B']}}]}
        f.write_text('sample_id\tvalue\nsample-B\t1\nsample-A\t2\n')
        agent.check_final_contract(c,out)
        for content in ('sample_id\tvalue\n0\t4\n1\t5\n2\t6\n',
                        'sample_id\tvalue\nsample-A\t1\nsample-A\t2\n',
                        'sample_id\twrong\nsample-A\t2\nsample-B\t4\n',
                        'sample_id\tvalue\n',
                        'sample_id\tvalue\nsample-A\t1\n'):
            with self.subTest(content=content):
                f.write_text(content)
                with self.assertRaisesRegex(ValueError,'Output contract qc.tsv'):
                    agent.check_final_contract(c,out)

    def test_worker_repairs_mismatched_planner_and_row_axis(self):
        c={'files':[{'name':'sample_qc.tsv','table':{'columns':['sample_id','library_size'],'rows':2,'key':'sample_id','keys':['a','b']}}]}
        objective=OBJ+'\nOutput contract: '+json.dumps(c)
        plan=agent.validate_plan({'stages':[dict(RAW_PLAN['stages'][1],outputs=['results.tsv'])]})
        run=self.root/'run';run.mkdir()
        state={'run_id':'test','accession':'','objective':objective,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state);prompts=[]
        def gen(prompt,raw):
            prompts.append(prompt)
            return response('print("attempt '+str(len(prompts))+'")')
        def runner(inputs,previous,script,out,log):
            f=out/'sample_qc.tsv'
            if len(prompts)==1:
                f.write_text('sample_id\tlibrary_size\n0\t7\n1\t8\n2\t9\n')
            else:
                f.write_text('sample_id\tlibrary_size\na\t2\nb\t4\n')
            return 0,'ok'
        with patch.object(ex,'generate_plan',return_value=plan),patch.object(ex,'generate',side_effect=gen),patch.object(ex,'docker_execute',side_effect=runner),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{})
        state=read_state(run)
        self.assertEqual(state['status'],'executed_unvalidated',state.get('error'))
        self.assertEqual(state['agent_plan'][0]['planner_outputs'],['results.tsv'])
        self.assertEqual(state['agent_plan'][0]['outputs'],['sample_qc.tsv'])
        self.assertEqual(len(prompts),2)
        self.assertIn('expected 2 data rows; got 3',prompts[1])
        self.assertIn('FAILED SOURCE',prompts[1])
        self.assertTrue((run/'previous'/'agent_01'/'sample_qc.tsv').exists())
        self.assertTrue(research_bundle.build(run,state,'dynamic',False,False))

    def test_single_script_mode_is_explicit_and_generic(self):
        contract={'mode':'single_script','files':[{'name':'summary.csv'},{'name':'figure.png'}]}
        objective=OBJ+'\nOutput contract: '+json.dumps(contract)
        self.assertEqual(agent.parse_output_contract(objective),contract)
        plan=agent.single_script_plan(contract)
        self.assertEqual(len(plan),1)
        self.assertEqual(plan[0]['outputs'],['summary.csv','figure.png'])
        self.assertEqual(plan[0]['output_contract'],contract)
        self.assertEqual(plan[0]['id'],'agent_01')
        self.assertIn('only executable stage',plan[0]['task'])
        for mode in ('auto',None,True,{},'single-script'):
            with self.subTest(mode=mode),self.assertRaisesRegex(ValueError,'contract mode'):
                agent.parse_output_contract(OBJ+'\nOutput contract: '+json.dumps(dict(contract,mode=mode)))
        for invalid in (None,{'files':contract['files']},dict(contract,mode='planned')):
            with self.assertRaises(ValueError):agent.single_script_plan(invalid)

    def test_single_script_worker_no_planner_and_contract_retry(self):
        contract={'mode':'single_script','files':[{'name':'sample_qc.tsv','table':{'columns':['sample_id','library_size'],'rows':2,'key':'sample_id','keys':['a','b']}}]}
        objective=OBJ+'\nOutput contract: '+json.dumps(contract)
        run=self.root/'atomic';run.mkdir()
        state={'run_id':'test','accession':'','objective':objective,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state);prompts=[]
        def gen(prompt,raw):
            prompts.append(prompt)
            return response('print("attempt '+str(len(prompts))+'")')
        def runner(inputs,previous,script,out,log):
            self.assertEqual(script.stem,'agent_01')
            if len(prompts)==1:
                (out/'wrong.tsv').write_text('not the required artifact')
            elif len(prompts)==2:
                (out/'sample_qc.tsv').write_text('sample_id\tlibrary_size\n0\t7\n1\t8\n2\t9\n')
            else:
                (out/'sample_qc.tsv').write_text('sample_id\tlibrary_size\na\t2\nb\t4\n')
            return 0,'ok'
        with patch.object(ex,'generate_plan') as planner,patch.object(ex,'generate',side_effect=gen),patch.object(ex,'docker_execute',side_effect=runner),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{})
            planner.assert_not_called()
        state=read_state(run)
        self.assertEqual(state['status'],'executed_unvalidated',state.get('error'))
        self.assertEqual(state['agent_mode'],'single_script')
        self.assertEqual(state['agent_plan_attempts'],[])
        self.assertEqual(state['completed'],2)
        self.assertEqual(state['total'],2)
        self.assertEqual(len(state['agent_plan']),1)
        self.assertEqual(len(prompts),3)
        self.assertIn('only executable stage',prompts[0])
        self.assertIn('sample_qc.tsv',prompts[0])
        self.assertIn('Required planned artifact missing or empty: sample_qc.tsv',prompts[1])
        self.assertIn('expected 2 data rows; got 3',prompts[2])
        self.assertTrue((run/'previous'/'agent_01'/'sample_qc.tsv').is_file())
        self.assertTrue(research_bundle.build(run,state,'dynamic',False,False))

    def test_independent_numerical_failure_retries_same_stage_without_reference_leak(self):
        import run_bioinformatics_benchmark as benchmark
        raw=benchmark.fixture(17)
        _,ref=benchmark.read_reference(raw,True)
        (self.inputs/'synthetic_counts.tsv.gz').write_bytes(raw)
        objective=benchmark.objective('synthetic_counts.tsv.gz',ref)
        run=self.root/'numeric';run.mkdir()
        state={'run_id':'test','accession':'','objective':objective,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state);prompts=[];checks=[]
        wrong=[dict(row,zero_count_pct=row['zero_count_pct']*25) for row in ref]
        validator=benchmark.reference_validator(ref,checks,self.root/'audit.json')
        def gen(prompt,unused):
            prompts.append(prompt)
            return response('print("attempt '+str(len(prompts))+'")')
        def runner(inputs,previous,script,out,log):
            (out/'sample_qc.tsv').write_bytes(benchmark.table_bytes(wrong if len(prompts)==1 else ref))
            return 0,'ok'
        with patch.object(ex,'generate_plan') as planner,patch.object(ex,'generate',side_effect=gen),patch.object(ex,'docker_execute',side_effect=runner),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{},final_validator=validator)
            planner.assert_not_called()
        state=read_state(run)
        self.assertEqual(state['status'],'executed_unvalidated',state.get('error'))
        self.assertEqual([c['passed'] for c in checks],[False,True])
        attempts=[s for s in state['steps'] if s['stage']=='agent_01']
        self.assertEqual([s['independent_validation'] for s in attempts],['failed','passed'])
        self.assertEqual(attempts[0]['error_category'],'independent_validation')
        self.assertIn('number of original gene rows',prompts[1])
        self.assertIn('FAILED SOURCE',prompts[1])
        for error in checks[0]['errors']:
            self.assertNotIn(error,prompts[1])
        self.assertEqual(json.loads((self.root/'audit.json').read_text()),checks)
        self.assertEqual((run/'previous'/'agent_01'/'sample_qc.tsv').read_bytes(),benchmark.table_bytes(ref))

    def test_independent_validator_never_accepts_persistent_wrong_result(self):
        from backend.services.agent_runtime import ValidationMismatch
        contract={'mode':'single_script','files':[{'name':'summary.tsv'}]}
        objective=OBJ+'\nOutput contract: '+json.dumps(contract)
        run=self.root/'invalid';run.mkdir()
        state={'run_id':'test','accession':'','objective':objective,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        def runner(inputs,previous,script,out,log):
            (out/'summary.tsv').write_text('id\tmetric\na\t123\n')
            return 0,'ok'
        with patch.object(ex,'generate',return_value=response('print("fixture")')),patch.object(ex,'docker_execute',side_effect=runner),patch.object(ex,'preflight',return_value='sha256:test'):
            def reject(out):raise ValidationMismatch('Independent metric check failed.')
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{},final_validator=reject)
        state=read_state(run)
        self.assertEqual(state['status'],'failed')
        self.assertEqual(state['completed'],1)
        self.assertEqual(len([s for s in state['steps'] if s.get('independent_validation')=='failed']),agent.MAX_ATTEMPTS)
        self.assertFalse((run/'previous'/'agent_01').exists())

    def test_independent_validator_infrastructure_error_does_not_retry(self):
        contract={'mode':'single_script','files':[{'name':'summary.tsv'}]}
        objective=OBJ+'\nOutput contract: '+json.dumps(contract)
        run=self.root/'validator_error';run.mkdir()
        state={'run_id':'test','accession':'','objective':objective,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        def runner(inputs,previous,script,out,log):
            (out/'summary.tsv').write_text('id\tmetric\na\t123\n')
            return 0,'ok'
        def unavailable(out):raise OSError('private validator error')
        with patch.object(ex,'generate',return_value=response('print("fixture")')) as gen,patch.object(ex,'docker_execute',side_effect=runner),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{},final_validator=unavailable)
        state=read_state(run)
        self.assertEqual(state['status'],'infrastructure_error')
        self.assertEqual(gen.call_count,1)
        self.assertNotIn('private validator error',state['error'])
        self.assertFalse((run/'previous'/'agent_01').exists())

    def test_qwen_thinking_setting(self):
        class Reply:
            def __enter__(self):return self
            def __exit__(self,*args):pass
            def read(self,*args):return json.dumps({'message':{'content':json.dumps(RAW_PLAN)},'done_reason':'stop'}).encode()
        for flag in ('0','1'):
            with patch('backend.services.dynamic_llm.urlopen',return_value=Reply()) as mock,patch.dict('os.environ',{'LLM_MODEL':'qwen3:8b','GEO_LLM_THINK':flag}):
                generate_plan(OBJ,self.inventory,'Observed table',self.root/'raw.json')
                self.assertIs(json.loads(mock.call_args.args[0].data)['think'],flag=='1')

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
