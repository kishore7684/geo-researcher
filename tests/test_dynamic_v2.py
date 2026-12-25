import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from openpyxl import Workbook
from backend.services import dynamic_executor as ex
from backend.services.dynamic_llm import build_prompt, validate, SYSTEM, MAX_PROMPT_BYTES, generate
from backend.services.dataset_inspector import inspect_directory
from backend.services.execution_state import save, read_state
from backend.services.data_explorer import explore_directory, evidence_summary, contradicted_raw_absence

def response(code='print("hello")'):
    return {'action':'run','language':'python','code':code,'reason':'test'}

class DynamicTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.root=Path(self.temp.name)
        self.src=self.root/'geo'/'GSE123'; self.src.mkdir(parents=True)
        w=Workbook(); s=w.active
        s.append(['gene','raw', 'normalized'])
        s.append(['A',2,1.5]); w.save(self.src/'counts.xlsx')
    def tearDown(self): self.temp.cleanup()
    def test_excel_preview(self):
        a=inspect_directory(self.src)[0]
        self.assertEqual(a['sheets'][0]['columns'],3)
        self.assertEqual(a['sheets'][0]['preview'][0],['gene','raw','normalized'])
    def test_schema_and_syntax(self):
        self.assertEqual(validate(response())['language'],'python')
        with self.assertRaises(SyntaxError): validate(response('bad syntax !!!'))
        with self.assertRaises(ValueError): validate({'scripts':[]})
        with self.assertRaises(ValueError): validate(dict(response(),language='bash'))
    def test_prompt_bound(self):
        prompt=build_prompt('analysis','x'*10000,{'title':'y'*10000},['z'*20000],['p'*10000],'a'*10000)
        self.assertLessEqual(len(prompt.encode())+len(SYSTEM.encode()),MAX_PROMPT_BYTES)
        self.assertIn('CURRENT stage: analysis',prompt)
    def test_ollama_native_schema(self):
        class Reply:
            def __enter__(self): return self
            def __exit__(self,*args): pass
            def read(self,*args): return json.dumps({'message':{'content':json.dumps(response())},'done_reason':'stop'}).encode()
        with patch('backend.services.dynamic_llm.urlopen',return_value=Reply()) as mock, patch.dict('os.environ',{'GEO_LLM_PROVIDER':'ollama','GEO_LLM_CONTEXT_TOKENS':'6144','LLM_BASE_URL':'http://localhost:11434/v1','LLM_MODEL':'phi4-mini:latest'}):
            self.assertEqual(generate('test',self.root/'raw.json')['action'],'run')
            payload=json.loads(mock.call_args.args[0].data)
            self.assertEqual(payload['options']['num_ctx'],6144)
            self.assertEqual(payload['options']['num_predict'],1800)
            self.assertIsInstance(payload['format'],dict)
            self.assertTrue((self.root/'raw.json').exists())
    def test_source_scope(self):
        with patch.object(ex,'DATA_ROOT',self.root/'geo'):
            self.assertEqual(ex.resolve_source('GSE123',str(self.src)),self.src)
            with self.assertRaises(ValueError): ex.resolve_source('GSE123',str(self.root))
            with self.assertRaises(ValueError): ex.resolve_source('../other',str(self.src))
    def worker(self, generator, runner, preflight=lambda:'sha256:test'):
        run=self.root/'run'; run.mkdir()
        state={'run_id':'test','accession':'GSE123','objective':'test','status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        with patch.object(ex,'generate',side_effect=generator) as m, patch.object(ex,'docker_execute',side_effect=runner), patch.object(ex,'preflight',side_effect=preflight):
            ex.LOCK.acquire()
            ex.worker(run,state,self.src,{'accession':'GSE123'},{})
            return run,read_state(run),m.call_count
    def test_sequential_retry_and_feedback(self):
        calls=[]
        def runner(inputs,prev,script,out,log):
            stage=script.stem; calls.append(stage)
            if stage=='analysis':
                self.assertTrue((prev/'preprocess'/'result.txt').exists())
                if calls.count('analysis')==1: return 1,'KeyError test'
            if stage=='report': self.assertTrue((prev/'analysis'/'result.txt').exists())
            (out/'result.txt').write_text(stage)
            return 0,'ok'
        prompts=[]
        def generator(prompt,raw):
            prompts.append(prompt); return response()
        run,state,n=self.worker(generator,runner)
        self.assertEqual(state['status'],'executed_unvalidated')
        self.assertEqual(calls,['preprocess','analysis','analysis','report'])
        self.assertIn('KeyError test',prompts[2])
        self.assertEqual(state['completed'],4)
        self.assertTrue((run/'previous'/'report'/'result.txt').exists())
    def test_schema_retry(self):
        def gen(prompt,raw):
            if not hasattr(gen,'called'):
                gen.called=True; raise ValueError('bad JSON')
            return response()
        def runner(inputs,prev,script,out,log):
            (out/'table.txt').write_text('data')
            return 0,'ok'
        _,state,n=self.worker(gen,runner)
        self.assertEqual(n,4); self.assertEqual(state['completed'],4)
    def test_block(self):
        def gen(prompt,raw):
            if prompt.startswith('CURRENT stage: preprocess:'): return response()
            return {'action':'block','language':'python','code':'','reason':'missing biological replicates'}
        def runner(inputs,prev,script,out,log):
            (out/'qc.txt').write_text('verified')
            return 0,'ok'
        _,state,n=self.worker(gen,runner)
        self.assertEqual(state['status'],'blocked'); self.assertEqual(n,2)
    def test_docker_failure_no_llm(self):
        def unavailable(): raise ex.InfrastructureError('Docker not running')
        _,state,n=self.worker(lambda *_:response(),lambda *_:(0,''),unavailable)
        self.assertEqual(n,0); self.assertEqual(state['status'],'infrastructure_error')
    def test_missing_artifact(self):
        with self.assertRaises(ValueError): ex.artifacts(self.src.parent)
    def test_interrupted_state(self):
        rid='a'*32
        run=self.root/rid; run.mkdir()
        save(run,{'status':'running'})
        with patch.object(ex,'ROOT',self.root): self.assertEqual(ex.status(rid)['status'],'interrupted')


    def raw_workbook(self):
        w=Workbook(); s=w.active
        s.append([None,'RAW COUNTS',None,'DESeq normalized counts'])
        s.append(['feature.IDs','A_rep1_raw','B_rep1_raw','A_norm'])
        s.append(['g1',4,9,1.2]); s.append(['g2',0,3,2.3])
        w.save(self.src/'counts.xlsx')
    def test_two_row_header_and_raw_stats(self):
        self.raw_workbook()
        profile=explore_directory(self.src)
        sheet=profile['files'][0]['sheets'][0]
        self.assertEqual(sheet['header_row_1based'],2)
        self.assertEqual(sheet['data_rows_scanned'],2)
        self.assertEqual(sheet['verified_raw_labeled_integer_columns'],['A_rep1_raw','B_rep1_raw'])
        self.assertIn('A_rep1_raw',evidence_summary(profile))
        self.assertTrue(contradicted_raw_absence('Raw counts are missing',profile))
        self.assertFalse(contradicted_raw_absence('Raw counts available but biological replicate independence not verified',profile))
    def test_preprocessing_refusal_retries(self):
        self.raw_workbook()
        calls=[]
        def gen(prompt,raw):
            calls.append(prompt)
            if len(calls)==1: return {'action':'block','language':'python','code':'','reason':'raw counts missing'}
            return response()
        def runner(inputs,prev,script,out,log):
            self.assertTrue((prev/'explore'/'data_profile.json').exists())
            (out/'table.txt').write_text('verified')
            return 0,'ok'
        run,state,n=self.worker(gen,runner)
        self.assertEqual(state['status'],'executed_unvalidated')
        self.assertEqual(n,4)
        self.assertIn('Verified raw-labeled columns',calls[0])
    def test_analysis_false_raw_refusal_retries(self):
        self.raw_workbook()
        calls=[]
        def gen(prompt,raw):
            calls.append(prompt)
            if len(calls)==2: return {'action':'block','language':'r','code':'','reason':'The raw counts are missing.'}
            return response()
        def runner(inputs,prev,script,out,log):
            (out/'table.txt').write_text('verified')
            return 0,'ok'
        _,state,n=self.worker(gen,runner)
        self.assertEqual(state['status'],'executed_unvalidated')
        self.assertEqual(n,4)
        self.assertIn('contradicts measured',calls[2])
    def test_fractional_and_missing_raw_do_not_verify(self):
        w=Workbook(); s=w.active
        s.append(['gene','A_raw','B_raw','C_raw'])
        s.append(['g1',1.1,5,3]); s.append(['g2',2,None,-1])
        w.save(self.src/'counts.xlsx')
        sheet=explore_directory(self.src)['files'][0]['sheets'][0]
        self.assertEqual(sheet['verified_raw_labeled_integer_columns'],[])
    def test_preprocess_schema_requires_run(self):
        class Reply:
            def __enter__(self): return self
            def __exit__(self,*args): pass
            def read(self,*args): return json.dumps({'message':{'content':json.dumps(response())},'done_reason':'stop'}).encode()
        with patch('backend.services.dynamic_llm.urlopen',return_value=Reply()) as mock, patch.dict('os.environ',{'GEO_LLM_PROVIDER':'ollama','GEO_LLM_CONTEXT_TOKENS':'6144','LLM_BASE_URL':'http://localhost:11434/v1'}):
            generate('CURRENT stage: preprocess: inspect',self.root/'raw.json')
            payload=json.loads(mock.call_args.args[0].data)
            self.assertEqual(payload['format']['properties']['action']['enum'],['run'])

if __name__=='__main__': unittest.main()
