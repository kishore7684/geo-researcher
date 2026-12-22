import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from backend.services.library_contract import check_python_api, guidance
from backend.services.dataset_inspector import inspect_file
from backend.services.dynamic_llm import build_prompt, SYSTEM, MAX_PROMPT_BYTES

class LibraryContractTests(unittest.TestCase):
    def test_fake_imports(self):
        for code in ('import grnboost2 as gb','from arboreto import grnboost2'):
            with self.assertRaisesRegex(ValueError,'arboreto.algo'):
                check_python_api(code,'analysis')
        with self.assertRaisesRegex(ValueError,'SCENIC'):
            check_python_api('import aucell as au','analysis')
    def test_scanpy_api(self):
        for code in ('import scanpy as sc\nsc.pp.high_pass_filter(a)',
                     'import scanpy as sc\nsc.pp.normalize_total(a,group="leiden")',
                     'import scanpy as sc\na=sc.pp.normalize_total(a)',
                     'from scanpy import pp\npp.high_pass_filter(a)'):
            with self.assertRaises(ValueError): check_python_api(code,'preprocess')
        check_python_api('import scanpy as sc\nsc.pp.normalize_total(a)\nsc.pp.log1p(a)','preprocess')
    def test_stage_contract(self):
        code='from arboreto.algo import grnboost2\nr=grnboost2(expression_data=x,tf_names=tfs)'
        with self.assertRaisesRegex(ValueError,'Move'): check_python_api(code,'preprocess')
        check_python_api(code,'analysis')
        with self.assertRaisesRegex(ValueError,'tf_names'):
            check_python_api('from arboreto.algo import grnboost2\ngrnboost2(x)','analysis')
        with self.assertRaisesRegex(ValueError,'Move'):
            check_python_api('import scanpy as sc\nsc.tl.leiden(a)','report')
    def test_text_cannot_be_read_as_h5ad(self):
        with self.assertRaisesRegex(ValueError,'text matrix'):
            check_python_api('import anndata as ad\na=ad.read_h5ad("/inputs/x.txt.gz")','preprocess')
    def test_wide_matrix_bounded_preview(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'matrix.txt.gz'
            with gzip.open(p,'wt') as f:
                f.write('gene\t'+'\t'.join('cell'+str(i) for i in range(1422))+'\n')
                f.write('g1\t'+'\t'.join(['0.5']*1422)+'\n')
            profile=inspect_file(p)
            self.assertEqual(profile['matrix_preview']['field_counts'],[1423,1423])
            self.assertEqual(profile['matrix_preview']['first_fields'][1][1],'0.5')
            prompt=build_prompt('preprocess: '+guidance(['single_cell','grn'],'preprocess'),'inspect',{},[profile],[],'')
            self.assertIn('Observed matrix preview',prompt)
            self.assertIn('arboreto.algo',prompt)
            self.assertLessEqual(len((SYSTEM+prompt).encode()),MAX_PROMPT_BYTES)
    def test_worker_rejects_before_docker_and_retries(self):
        from backend.services import dynamic_executor as ex
        from backend.services.execution_state import read_state
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); source=root/'src'; source.mkdir(); run=root/'run'; run.mkdir()
            (source/'input.tsv').write_text('gene_id\tx\ny\t1\n')
            state={'run_id':'test','accession':'GSE123','objective':'custom single cell','status':'queued','completed':0,'total':4,'steps':[],'dependency_profiles':['grn']}
            calls=[]; prompts=[]
            def generate(prompt,path):
                prompts.append(prompt)
                code='import grnboost2 as gb' if len(prompts)==1 else 'print(1)'
                return {'action':'run','language':'python','code':code,'reason':'stage'}
            def runner(inp,prev,script,out,log,**kwargs):
                calls.append(script.read_text()); (out/'data.txt').write_text('output')
                return 0,'ok'
            with patch.object(ex,'preflight',return_value='sha256:base'),patch.object(ex,'generate',side_effect=generate),patch.object(ex,'docker_execute',side_effect=runner):
                ex.LOCK.acquire(); ex.worker(run,state,source,{}, {})
            self.assertEqual(read_state(run)['status'],'executed_unvalidated')
            self.assertEqual(calls,['print(1)']*3)
            self.assertIn('GRNBoost2 is a function',prompts[1])
            self.assertTrue((run/'preprocess_attempt_1/script/preprocess.py').exists())
