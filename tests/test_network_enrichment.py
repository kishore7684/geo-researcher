import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.stats import hypergeom
from backend.services import network_enrichment_math as math
from backend.services import network_enrichment_jobs as jobs

class ExtensionTests(unittest.TestCase):
    def test_ora_and_zero_overlap_bh(self):
        bg=[str(i) for i in range(30)]
        terms={'A':set(bg[:5]),'B':set(bg[5:10]),'too_small':{'1'}}
        r=math.ora(['0','1','2','missing'],bg,terms).set_index('term')
        self.assertEqual(set(r.index),{'A','B'})
        self.assertAlmostEqual(r.loc['A','p_value'],hypergeom.sf(2,30,5,3))
        self.assertAlmostEqual(r.loc['A','p_adjusted'],min(1,2*r.loc['A','p_value']))
        self.assertEqual(r.loc['B','p_value'],1)
        self.assertEqual(r.loc['A','query_size'],3)
    def test_bh(self):
        np.testing.assert_allclose(math.bh([.04,.01,.03]),[.04,.03,.04])
    def test_reference_validation(self):
        self.assertEqual(math.parse_tf('Trp63\nKlf4\n'),['Trp63','Klf4'])
        with self.assertRaises(ValueError):math.parse_tf('x\nx\n')
        with self.assertRaises(ValueError):math.parse_gmt('a\tdesc\n')
        self.assertEqual(math.parse_gmt('a\tdesc\tx\ty\n'),{'a':{'x','y'}})
        with self.assertRaises(ValueError):jobs.config_for('grn','a\nb','reviewed source',True,False,20,10,'',50)
        cfg=jobs.config_for('grn','a\nb','reviewed source',True,True,20,10,'',50)
        self.assertEqual(cfg['target_limit'],10)
        self.assertEqual(len(cfg['reference_sha256']),64)
    def test_artifact_allowlist(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);jid='a'*32
            folder=root/'grn_v29'/jid/'output';folder.mkdir(parents=True)
            (folder/'grn_edges.tsv').write_text('ok')
            state={'status':'completed','job_id':jid,'files':['grn_edges.tsv','../state.json']}
            self.assertIsNotNone(jobs.product(root,'grn',state,'grn_edges.tsv'))
            self.assertIsNone(jobs.product(root,'grn',state,'../state.json'))
            self.assertIsNone(jobs.product(root,'enrichment',state,'grn_edges.tsv'))
    def test_worker_grn_explicit_dependency_and_immutable_original(self):
        from backend.services import single_cell_results as sc
        from backend.services import reviewed_single_cell as workflow
        image='sha256:'+'a'*64
        state={'objective':'Reviewed single-cell counts: x.tsv | genes_by_cells | UMI | cells=3',
            'steps':[{'stage':n,'generator':'deterministic','status':'passed_execution','image_id':image} for n,_ in workflow.STAGES],
            'dependency_environments':[{'profiles':['single_cell'],'image_id':image}]}
        class ImmediateThread:
            def __init__(self,target,args,daemon):self.target=target;self.args=args
            def start(self):self.target(*self.args)
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);p=root/'previous'/'cluster'/'analyzed.h5ad';p.parent.mkdir(parents=True);p.write_bytes(b'original')
            def run(inp,prev,script,out,log,**kwargs):
                self.assertEqual((inp/'reference.txt').read_text(),'a\nb')
                self.assertEqual(prev,root/'previous')
                self.assertEqual(kwargs['image'],image)
                for name in jobs.FILES['grn']:(out/name).write_bytes(b'\x89PNG\r\n\x1a\n' if name.endswith('.png') else b'output')
                return 0,'ok'
            with patch.object(jobs.threading,'Thread',ImmediateThread),patch.object(jobs.ex,'preflight',return_value='sha256:base'),patch.object(jobs.DependencyManager,'ensure',return_value=image) as prepare,patch.object(jobs.ex,'docker_execute',side_effect=run):
                jobs.start(root,state,'grn','a\nb','reviewed',True,True)
                self.assertEqual(jobs.status(root,'grn')['status'],'completed')
                self.assertEqual(prepare.call_args.args[0],{'single_cell','grn'})
                self.assertEqual(p.read_bytes(),b'original')
            self.assertTrue(jobs.ex.LOCK.acquire(blocking=False));jobs.ex.LOCK.release()
