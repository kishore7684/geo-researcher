import tempfile
import unittest
import gzip
from pathlib import Path
from unittest.mock import patch
from backend.services import reviewed_single_cell as sc

class ReviewedSingleCellTests(unittest.TestCase):
    def test_counts_axes_and_ercc_preserved_at_load(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'input.txt.gz'
            with gzip.open(p,'wt') as f:
                f.write('Gene\\Cell\t001\t002\t003\nERCC-00002\t4\t5\t6\n001\t1\t2\t3\nG2\t0\t2\t4\nG3\t2\t4\t6\n')
            x,cells,genes=sc.load_counts(p,3)
            self.assertEqual(x.shape,(3,4))
            self.assertEqual(cells,['001','002','003'])
            self.assertEqual(genes,['ERCC-00002','001','G2','G3'])
            self.assertEqual(x.toarray().tolist(),[[4,1,0,2],[5,2,2,4],[6,3,4,6]])
    def test_bad_counts_and_duplicate_labels(self):
        for source in ('id\ta\ta\tc\ng\t1\t2\t3\n','id\ta\tb\tc\ng\t1\t2.5\t3\n','id\ta\tb\tc\ng\t1\t-2\t3\n','id\ta\tb\tc\ng\t1\tNA\t3\n','id\ta\tb\tc\ng\t1\t2\t3\ng\t2\t3\t4\n'):
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)/'input.tsv';p.write_text(source)
                with self.assertRaises(ValueError): sc.load_counts(p,3)
    def test_explicit_recipe(self):
        obj='Reviewed single-cell counts: x.tsv | genes_by_cells | UMI | cells=1422'
        self.assertTrue(sc.requested(obj))
        self.assertFalse(sc.requested('perform single-cell RNA sequencing clustering'))
        spec=sc.parse(obj,[{'name':'x.tsv'}])
        self.assertEqual(spec['cells'],1422)
        for obj2 in (obj.replace('UMI','TPM'),obj.replace('x.tsv','../x.tsv'),obj.replace('genes_by_cells','cells_by_genes')):
            with self.assertRaises(ValueError): sc.parse(obj2,[{'name':'x.tsv'}])
        for stage,_ in sc.STAGES:
            compile(sc.script_for(stage,spec),'<generated>','exec')
    def test_worker_skips_model_and_preserves_stage_results(self):
        from backend.services import dynamic_executor as ex
        from backend.services.execution_state import read_state
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);source=root/'source';source.mkdir();run=root/'run';run.mkdir()
            (source/'input.tsv').write_text('id\ta\tb\tc\ng\t1\t2\t3\n')
            state={'run_id':'test','accession':'GSE123','objective':'Reviewed single-cell counts: input.tsv | genes_by_cells | UMI | cells=3','status':'queued','completed':0,'total':4,'steps':[],'dependency_profiles':['single_cell']}
            stages=[]
            def runner(inp,prev,script,out,log,**kwargs):
                stage=script.stem
                stages.append(stage)
                for name in sc.REQUIRED[stage]:
                    content=b'\x89PNG\r\n\x1a\n' if name.endswith('.png') else b'test'
                    (out/name).write_bytes(content)
                return 0,'ok'
            with patch.object(ex,'preflight',return_value='sha256:base'),patch.object(ex,'generate') as llm,patch.object(ex.DependencyManager,'ensure',return_value='sha256:base') as deps,patch.object(ex,'docker_execute',side_effect=runner):
                ex.LOCK.acquire();ex.worker(run,state,source,{}, {})
                llm.assert_not_called()
                self.assertEqual(deps.call_count,6)
                self.assertTrue(all('single_cell' in args[0][0] for args in deps.call_args_list))
            result=read_state(run)
            self.assertEqual(result['status'],'executed_unvalidated')
            self.assertEqual(result['completed'],7)
            self.assertEqual(stages,[s for s,_ in sc.STAGES])
            self.assertTrue((run/'previous/cluster/analyzed.h5ad').exists())
