import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
from backend.services import communication_math as cm
from backend.services import communication_jobs as jobs
from backend.routers import dynamic
from test_single_cell_results import state

REF='interaction_id\tligand\treceptor\nLR1\tL1|L2\tR1\nLR2\tL1\tR1\nLR3\tMISSING\tR1\n'
GENES=['L1','L2','R1']
LABELS=['0']*5+['1']*5
# In sender 0, L1/L2 expressed in disjoint cells; receptor in receiver 1.
X=np.log1p([[10,0,0],[10,0,0],[0,20,0],[0,20,0],[0,0,0]]+[[0,0,9]]*5)

class CommunicationTests(unittest.TestCase):
    def test_complex_detection_and_score(self):
        e,c,v,a=cm.screen(X,GENES,LABELS,cm.parse_reference(REF),['0'],['1'],.1)
        self.assertEqual(list(e.interaction_id),['LR2'])
        self.assertAlmostEqual(e.iloc[0].support_score,6)
        self.assertEqual(e.iloc[0].ligand_fraction,.4)
        self.assertEqual(c.iloc[0].mapped_interactions,2)
        self.assertEqual(c.iloc[0].candidate_count,1)
        self.assertFalse(v.iloc[2].mapped)
        self.assertEqual(a[(a.arm=='L1|L2')&(a.cluster=='0')].iloc[0].detected_cells,0)
    def test_threshold_and_missing(self):
        e,c,v,a=cm.screen(X,GENES,LABELS,cm.parse_reference(REF),['0'],['1'],.5)
        self.assertTrue(e.empty);self.assertEqual(c.iloc[0].candidate_count,0)
        e,c,v,a=cm.screen(np.zeros((10,0)),[],LABELS,cm.parse_reference(REF),['0'],['1'],.1)
        self.assertTrue(e.empty);self.assertEqual(c.iloc[0].mapped_interactions,0);self.assertTrue(a.empty)
    def test_invalid_reference(self):
        for r in ('bad',REF+'LR4\tL2|L1\tR1\n',REF+'LR4\tL1|L1\tR1\n'):
            with self.assertRaises(ValueError):cm.parse_reference(r)
        with self.assertRaises(ValueError):cm.screen(X,GENES,LABELS,cm.parse_reference(REF),['0'],['0'],.1)
    def test_worker_integrity_and_audit(self):
        class ImmediateThread:
            def __init__(self,target,args,daemon):self.target=target;self.args=args
            def start(self):self.target(*self.args)
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);h5=root/'previous'/'cluster'/'analyzed.h5ad';h5.parent.mkdir(parents=True);h5.write_bytes(b'original')
            r=root/'previous'/'report'/'cluster_assignments.tsv';r.parent.mkdir()
            pd.DataFrame({'cell_id':[str(i) for i in range(10)],'cluster':LABELS}).to_csv(r,sep='\t',index=False)
            raw=r.read_bytes()
            def execute(inp,previous,script,out,log,**kw):
                self.assertEqual(previous,root/'previous')
                self.assertEqual((inp/'reference.tsv').read_text(),REF)
                self.assertEqual(kw['image'],jobs.sc.locate_image(state()))
                for t,n in zip(cm.screen(X,GENES,LABELS,cm.parse_reference(REF),['0'],['1'],.1),['interactions.tsv','communication_counts.tsv','reference_coverage.tsv','arm_expression.tsv']):t.to_csv(out/n,sep='\t',index=False)
                (out/'communication.png').write_bytes(b'\x89PNG\r\n\x1a\n');(out/'communication_methods.json').write_text('{}');return 0,'ok'
            with self.assertRaises(ValueError):jobs.start(root,state(),REF,'source',False,['0'],['1'],.1,False)
            with patch.object(jobs.threading,'Thread',ImmediateThread),patch.object(jobs,'inspect_image',return_value={'id':jobs.sc.locate_image(state())}),patch.object(jobs.ex,'docker_execute',side_effect=execute):
                jobs.start(root,state(),REF,'reference',True,['0'],['1'],.1,False)
                result=jobs.status(root);self.assertEqual(result['status'],'completed',result)
                self.assertEqual(result['numerical_checks']['candidate_rows'],1)
                self.assertEqual(h5.read_bytes(),b'original');self.assertEqual(r.read_bytes(),raw)
                self.assertIsNone(jobs.product(root,result,'../state.json'))
                with patch.object(dynamic,'completed_run',return_value=(root,state())):
                    self.assertEqual(dynamic.communication_status('x'),result)
                    with self.assertRaises(dynamic.HTTPException):dynamic.communication_file('x','interactions.tsv','incorrect')
                out=jobs.product(root,result,'interactions.tsv');e=pd.read_csv(out,sep='\t');e['support_score']=99;e.to_csv(out,sep='\t',index=False)
                with self.assertRaises(ValueError):jobs.audit(root,out.parent.parent,result['configuration'])
            self.assertTrue(jobs.ex.LOCK.acquire(blocking=False));jobs.ex.LOCK.release()
