import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import pandas as pd
from backend.services import cell_annotation as ann
from backend.routers import dynamic
from test_single_cell_results import state,tables

REF='cell_type\tgene_id\nA\tA1\nA\tA2\nA\tA3\nB\tB1\nB\tB2\nB\tB3\n'
MARKERS='cluster\trank\tgene_id\tscore\tlog2_fold_change\n0\t1\tA1\t2\t1\n0\t2\tA2\t2\t1\n0\t3\tB1\t2\t-1\n1\t1\tB1\t2\t1\n'

class AnnotationTests(unittest.TestCase):
    def test_reference_and_score(self):
        ref=ann.parse_reference(REF)
        cells=pd.DataFrame({'cell_id':['001','002','003'],'cluster':['0','1','2']})
        s,c,r=ann.score(cells,ann.sc.read_tsv(MARKERS.encode()),ref)
        self.assertEqual(list(s.suggested_cell_type),['A','Unassigned','Unassigned'])
        self.assertAlmostEqual(s.iloc[0].support_fraction,2/3)
        self.assertEqual(list(c.cell_id),['001','002','003'])
        self.assertEqual(len(r),6)
        self.assertEqual(s.iloc[2].status,'no_positive_markers')
    def test_ambiguous_and_exact_matching(self):
        cells=pd.DataFrame({'cell_id':['1'],'cluster':['0']})
        m=pd.DataFrame({'cluster':['0']*4,'rank':[1,2,3,4],'gene_id':['A1','A2','B1','B2'],'score':[1]*4,'log2_fold_change':[1]*4})
        s,_,_=ann.score(cells,m,ann.parse_reference(REF))
        self.assertEqual(s.iloc[0].status,'ambiguous_candidates')
        m.gene_id=m.gene_id.str.lower()
        self.assertEqual(ann.score(cells,m,ann.parse_reference(REF))[0].iloc[0].matched_markers,0)
    def test_malformed(self):
        for bad in ['not tsv',REF+'A\tA1\n',REF.replace('A\t','Unassigned\t'),REF.replace('A\t','@bad\t')]:
            with self.assertRaises(ValueError):ann.parse_reference(bad)
        m=ann.sc.read_tsv(MARKERS.encode())
        with self.assertRaises(ValueError):ann.score(pd.DataFrame({'cell_id':['1'],'cluster':['0']}),m,ann.parse_reference(REF))
    def test_start_review_and_immutable_original(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            for n,b in tables().items():
                p=root/'previous'/ann.sc.SC_PRODUCTS[n]/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
            mf=root/'markers_v28'/('a'*32)/'output'
            mf.mkdir(parents=True);(mf/'markers.tsv').write_text(MARKERS)
            ann.write_json(root/'markers_v28'/'state.json',{'status':'completed','job_id':'a'*32,'files':['markers.tsv']})
            with self.assertRaises(ValueError):ann.start(root,state(),REF,'source',False,50)
            s=ann.start(root,state(),REF,'reviewed source',True,50)
            auto=ann.product(root,s,'cluster_annotations.tsv').read_bytes()
            self.assertIsNone(ann.product(root,s,'../state.json'))
            with self.assertRaises(ValueError):ann.review(root,state(),s['job_id'],None,[{'cluster':'0','cell_type':'Other'}],'Reviewer','Evidence')
            rows=[{'cluster':'0','cell_type':'Other'},{'cluster':'1','cell_type':'Unassigned'}]
            r=ann.review(root,state(),s['job_id'],None,rows,'Reviewer','Evidence')
            reviewed=ann.product(root,r,'reviewed_cells.tsv').read_bytes()
            self.assertIn(b'Other',reviewed)
            self.assertEqual(ann.product(root,r,'cluster_annotations.tsv').read_bytes(),auto)
            with self.assertRaises(RuntimeError):ann.review(root,state(),s['job_id'],None,rows,'Reviewer','Evidence')
            second=ann.review(root,state(),s['job_id'],r['review_id'],rows,'Reviewer','Updated evidence')
            self.assertNotEqual(second['review_id'],r['review_id'])
            self.assertEqual(ann.product(root,r,'reviewed_cells.tsv').read_bytes(),reviewed)
            for n,b in tables().items():self.assertEqual((root/'previous'/ann.sc.SC_PRODUCTS[n]/n).read_bytes(),b)
            with patch.object(dynamic,'completed_run',return_value=(root,state())):
                self.assertEqual(dynamic.annotation_status('x'),second)
                with self.assertRaises(dynamic.HTTPException):dynamic.annotation_file('x','reference.tsv',s['job_id'],r['review_id'])
                self.assertTrue(Path(dynamic.annotation_file('x','reviewed_cells.tsv',s['job_id'],second['review_id']).path).is_file())
            self.assertTrue(ann.ex.LOCK.acquire(blocking=False));ann.ex.LOCK.release()
