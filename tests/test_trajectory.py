import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from backend.services import trajectory_math as tm
from backend.services import trajectory_jobs as jobs
from backend.routers import dynamic
from test_single_cell_results import state

class TrajectoryTests(unittest.TestCase):
    def test_disconnected_and_root(self):
        graph=np.zeros((7,7))
        for i,j in [(0,1),(1,2),(2,3),(3,4),(5,6)]:graph[i,j]=graph[j,i]=1
        total,comp,mask=tm.component_info(csr_matrix(graph),2,7)
        self.assertEqual(total,2)
        np.testing.assert_array_equal(mask,[True]*5+[False]*2)
        pt=tm.pseudotime_table(list('abcdefg'),['0']*5+['1']*2,np.zeros((7,2)),comp,mask,2,[1,.4,0,.2,.7])
        self.assertTrue(pt.loc[5:,'pseudotime'].isna().all())
        self.assertEqual(pt.loc[2,'pseudotime'],0)
        self.assertEqual(tm.summaries(pt).reachable_cells.tolist(),[5,0])
        with self.assertRaises(ValueError):tm.component_info(graph,5,7)
        with self.assertRaises(ValueError):tm.pseudotime_table(list('abcdefg'),['0']*7,np.zeros((7,2)),comp,mask,2,[1,.4,.2,.2,.7])
    def test_paga_undirected_edges(self):
        e=tm.paga_edges(['0','1','2'],[[0,.4,0],[.4,0,.3],[0,.3,0]])
        self.assertEqual(len(e),2);self.assertEqual(e.connectivity.tolist(),[.4,.3])
        self.assertTrue(tm.paga_edges(['0','1'],[[0,0],[0,0]]).empty)
        with self.assertRaises(ValueError):tm.paga_edges(['0','1'],[[0,.4],[.2,0]])
    def test_worker_and_audit(self):
        class ImmediateThread:
            def __init__(self,target,args,daemon):self.target=target;self.args=args
            def start(self):self.target(*self.args)
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);p=root/'previous'/'cluster'/'analyzed.h5ad';p.parent.mkdir(parents=True);p.write_bytes(b'original')
            ids=['001','002','003','004','005','006'];labels=['0','0','0','1','1','1'];xy=np.arange(12).reshape(6,2)
            report=pd.DataFrame(dict(cell_id=ids,cluster=labels,umap1=xy[:,0],umap2=xy[:,1]))
            r=root/'previous'/'report'/'cluster_assignments.tsv';r.parent.mkdir();report.to_csv(r,sep='\t',index=False)
            before=r.read_bytes()
            def execute(inputs,previous,script,out,log,**kw):
                cfg=json.loads((inputs/'config.json').read_text())
                self.assertEqual(cfg['root_cell_id'],'001');self.assertEqual(previous,root/'previous')
                self.assertEqual(kw['image'],jobs.sc.locate_image(state()))
                pt=tm.pseudotime_table(ids,labels,xy,np.array([0]*5+[1]),np.array([True]*5+[False]),0,[0,.2,.3,.8,1])
                pt.to_csv(out/'pseudotime.tsv',sep='\t',index=False)
                tm.summaries(pt).to_csv(out/'trajectory_clusters.tsv',sep='\t',index=False)
                tm.paga_edges(['0','1'],[[0,.5],[.5,0]]).to_csv(out/'paga_edges.tsv',sep='\t',index=False)
                for n in ('paga.png','pseudotime.png'):(out/n).write_bytes(b'\x89PNG\r\n\x1a\n')
                (out/'trajectory_methods.json').write_text('{}')
                return 0,'ok'
            with self.assertRaises(ValueError):jobs.start(root,state(),'001','root',False)
            with self.assertRaises(ValueError):jobs.start(root,state(),'nonexistent','root',True)
            with patch.object(jobs.threading,'Thread',ImmediateThread),patch.object(jobs,'inspect_image',return_value={'id':jobs.sc.locate_image(state())}),patch.object(jobs.ex,'docker_execute',side_effect=execute):
                jobs.start(root,state(),'001','exploratory',True)
                result=jobs.status(root)
                self.assertEqual(result['status'],'completed',result)
                self.assertEqual(result['numerical_checks']['reachable_cells'],5)
                self.assertIsNone(jobs.product(root,result,'../state.json'))
                self.assertEqual(p.read_bytes(),b'original');self.assertEqual(r.read_bytes(),before)
                with patch.object(dynamic,'completed_run',return_value=(root,state())):
                    self.assertEqual(dynamic.trajectory_status('x'),result)
                    with self.assertRaises(dynamic.HTTPException):dynamic.trajectory_file('x','pseudotime.tsv','wrong')
                    self.assertTrue(Path(dynamic.trajectory_file('x','pseudotime.tsv',result['job_id']).path).is_file())
                out=jobs.product(root,result,'pseudotime.tsv').parent
                t=jobs.sc.read_tsv((out/'pseudotime.tsv').read_bytes());t.loc[t.cell_id=='006','pseudotime']='0.8';t.to_csv(out/'pseudotime.tsv',sep='\t',index=False)
                with self.assertRaises(ValueError):jobs.audit(root,out,result['configuration'])
            self.assertTrue(jobs.ex.LOCK.acquire(blocking=False));jobs.ex.LOCK.release()
    def test_restart_state(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);base=jobs.base_for(root,True)
            jobs.write_json(base/'state.json',{'status':'running','files':[]})
            self.assertEqual(jobs.status(root)['status'],'interrupted')
