import tempfile
import gzip
import json
import unittest
from pathlib import Path
from backend.services import workspace_store as ws, workspace_count_review as r, input_review
from backend.services.data_explorer import explore_directory

class ReviewTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.store=ws.Store(Path(self.tmp.name)/'store')
        self.owner='a'*32;self.other='b'*32
        with self.store.conn() as c:
            for uid,name in [(self.owner,'alice'),(self.other,'bobby')]:
                c.execute('INSERT INTO users VALUES (?,?,?,?)',(uid,name,'salt','password'))
        self.pid=self.store.create_project(self.owner,'test','GSE123','custom objective')['id']
        self.cols=['MW1_tissue_mock_1','MW2_tissue_mock_2','MW3_tissue_CoV2_1','MW4_tissue_CoV2_2']
        raw=('Gene,'+','.join(self.cols)+'\ng1,0,2,3,6\ng2,3,5,7,9\n').encode()
        self.store.upload(self.owner,self.pid,'counts.csv.gz',gzip.compress(raw))
        self.selection=dict(file='counts.csv.gz',sheet='table',id='Gene',columns=self.cols,raw_counts_reviewed=True)
        self.rows=[dict(sample_id=c,condition='tissue_mock' if i<2 else 'tissue_CoV2',biological_unit='synthetic_unit_'+str(i)) for i,c in enumerate(self.cols)]
    def save(self,rows=None,overwrite=False,confirmed=True):
        return r.save(self.store,self.owner,self.pid,self.selection,self.rows if rows is None else rows,confirmed,overwrite,'synthetic test evidence')
    def test_unlabeled_counts_review_and_queue(self):
        info=r.inspect(self.store,self.owner,self.pid)
        table=info['tables'][0];self.assertEqual(table['raw_labeled'],[])
        self.assertEqual(table['integer_columns'],self.cols)
        self.assertEqual(info['condition_suggestions'][self.cols[0]],'tissue_mock')
        self.save()
        job=r.queue(self.store,self.owner,self.pid,'tissue_CoV2','tissue_mock',[],'standard',0)
        self.assertEqual(job['objective'],'DESeq2 verified two-group: tissue_CoV2 vs tissue_mock')
        self.assertEqual(self.store.project(self.owner,self.pid)['objective'],'custom objective')
        source=self.store.job_dir(job)/'source'
        self.assertEqual(input_review.staged_selection(source,explore_directory(source))['columns'],self.cols)
        self.assertEqual(r.inspect(self.store,self.owner,self.pid)['review']['rows'],self.rows)
    def test_requires_review_and_independence(self):
        with self.assertRaises(ValueError):self.save(confirmed=False)
        for invalid in ('','synthetic_unit_1'):
            rows=[dict(x) for x in self.rows];rows[0]['biological_unit']=invalid
            with self.assertRaises(ValueError):self.save(rows=rows)
        with self.assertRaises(ValueError):r.queue(self.store,self.owner,self.pid,'tissue_CoV2','tissue_mock',[],'small',0)
    def test_ownership(self):
        with self.assertRaises(FileNotFoundError):r.inspect(self.store,self.other,self.pid)
        with self.assertRaises(FileNotFoundError):r.save(self.store,self.other,self.pid,self.selection,self.rows,True,False,'test')
        with self.assertRaises(FileNotFoundError):r.queue(self.store,self.other,self.pid,'tissue_CoV2','tissue_mock',[],'small',0)
    def test_stale_review_and_replacement(self):
        self.save()
        with self.assertRaises(ValueError):self.save()
        self.save(overwrite=True)
        source=self.store.project_dir(self.owner,self.pid)
        self.assertFalse(any(p.name.endswith('.bak') for p in source.iterdir()))
        (source/'sample_metadata.tsv').write_text('modified',encoding='utf-8')
        with self.assertRaises(ValueError):r.queue(self.store,self.owner,self.pid,'tissue_CoV2','tissue_mock',[],'small',0)
        self.assertIsNotNone(r.inspect(self.store,self.owner,self.pid)['review_error'])
    def test_wrong_contrast_and_noninteger(self):
        self.save()
        with self.assertRaises(ValueError):r.queue(self.store,self.owner,self.pid,'tissue_mock','tissue_mock',[],'small',0)
        self.store.delete_input(self.owner,self.pid,'counts.csv.gz')
        self.store.upload(self.owner,self.pid,'counts.csv.gz',gzip.compress(('Gene,'+','.join(self.cols)+'\ng1,0,2,3,6.5\ng2,3,5,7,9\n').encode()))
        with self.assertRaises(ValueError):self.save(overwrite=True)
