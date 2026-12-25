import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from openpyxl import Workbook
from backend.services import dynamic_executor as ex
from backend.services.dynamic_llm import generate, build_prompt
from backend.services.verified_deseq2 import requested, contrast_for, analysis_code
from backend.services.stage_validation import validate_code

class VerifiedTests(unittest.TestCase):
    def test_exact_contrast_and_code(self):
        design=[{'sample_id':a,'condition':b,'biological_unit':a}
                for a,b in [('a','Control'),('b','Control'),('c','Treatment'),('d','Treatment')]]
        objective='DESeq2 verified two-group: Treatment vs Control'
        self.assertTrue(requested(objective))
        self.assertEqual(contrast_for(objective,design),('Treatment','Control'))
        code=analysis_code(contrast_for(objective,design))
        self.assertIn('treatment <- "Treatment"',code)
        self.assertIn('control <- "Control"',code)
        self.assertIn('contrast=c("condition",treatment,control)',code)
        validate_code(code,'analysis','r',True)
        with self.assertRaises(ValueError): contrast_for(objective+' plus batch',design)
        with self.assertRaises(ValueError): contrast_for(objective,[dict(r,batch='1') for r in design])
        self.assertFalse(requested('Custom DESeq2 analysis'))
    def test_wrong_path_fails_before_docker(self):
        with self.assertRaisesRegex(ValueError,'counts.tsv'):
            validate_code('DESeq(dds); read.table("/inputs/data.xlsx")','analysis','r',True)
    def test_prior_paths_explicit(self):
        prompt=build_prompt('analysis','objective',{},[],[{'stage':'preprocess','artifacts':[{'name':'counts.tsv','preview':'x'*10000}]}],'')
        self.assertIn('/previous/preprocess/counts.tsv',prompt)
        self.assertNotIn('x'*100,prompt)
    def test_retry_budget(self):
        class Reply:
            def __enter__(self): return self
            def __exit__(self,*args): pass
            def read(self,*args): return json.dumps({'done_reason':'stop','message':{'content':json.dumps({'action':'run','language':'r','code':'print(1)','reason':'ok'})}}).encode()
        with tempfile.TemporaryDirectory() as d, patch('backend.services.dynamic_llm.urlopen',return_value=Reply()) as m, patch.dict('os.environ',{'GEO_LLM_PROVIDER':'ollama','GEO_LLM_CONTEXT_TOKENS':'6144','LLM_BASE_URL':'http://localhost:11434/v1'}):
            generate('CURRENT stage: analysis: Response truncated',Path(d)/'raw.json')
            opts=json.loads(m.call_args.args[0].data)['options']
            self.assertEqual(opts['num_predict'],3000)
            self.assertEqual(opts['num_ctx'],6144)
    def worker(self, metadata=True, fail=False):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); source=root/'inputs'; source.mkdir(); run=root/'run'; run.mkdir()
            w=Workbook(); s=w.active
            s.append(['gene_id','a_raw','b_raw','c_raw','d_raw']); s.append(['g',2,3,4,5]); w.save(source/'different.xlsx')
            if metadata:
                (source/'sample_metadata.tsv').write_text('sample_id\tcondition\tbiological_unit\na_raw\tA\tu1\nb_raw\tA\tu2\nc_raw\tB\tu3\nd_raw\tB\tu4\n')
            state={'run_id':'test','accession':'GSE123','objective':'DESeq2 verified two-group: B vs A','status':'queued','completed':0,'total':4,'steps':[]}
            calls=[]
            def runner(inputs,previous,script,out,log):
                calls.append(script.stem)
                if script.stem=='preprocess':
                    for n in ('counts.tsv','sample_identifiers.tsv','qc.json'): (out/n).write_text('dummy')
                elif script.stem=='analysis':
                    self.assertIn('treatment <- "B"',script.read_text())
                    if fail: return 1,'R failure'
                    (out/'deseq2_results.tsv').write_text('gene_id\tlog2FoldChange\tpvalue\tpadj\ng\t1\t0.01\t0.02\n')
                    (out/'methods.txt').write_text('dummy')
                else:
                    (out/'report.txt').write_text('dummy')
                    (out/'volcano.png').write_bytes(b'\x89PNG\r\n\x1a\n')
                return 0,'ok'
            with patch.object(ex,'generate',side_effect=AssertionError('must not use LLM')) as m, patch.object(ex,'preflight',return_value='sha256:test'),patch.object(ex,'docker_execute',side_effect=runner):
                ex.LOCK.acquire()
                ex.worker(run,state,source,{}, {})
                self.assertEqual(m.call_count,0)
            return state,calls
    def test_verified_worker(self):
        state,calls=self.worker()
        self.assertEqual(state['status'],'executed_unvalidated')
        self.assertEqual(calls,['preprocess','analysis','report'])
    def test_metadata_gate_retained(self):
        state,calls=self.worker(metadata=False)
        self.assertEqual(state['status'],'blocked')
        self.assertEqual(calls,['preprocess'])
    def test_trusted_failure_is_not_retried(self):
        state,calls=self.worker(fail=True)
        self.assertEqual(state['status'],'failed')
        self.assertEqual(calls,['preprocess','analysis'])
