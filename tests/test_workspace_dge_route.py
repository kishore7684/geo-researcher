import unittest
from backend.services import workspace_objective as routing
from backend.services import workspace_count_review as review
import test_workspace_count_review as fixtures

class DGERoutingTests(unittest.TestCase):
    setUp=fixtures.ReviewTests.setUp
    save=fixtures.ReviewTests.save

    def test_plain_language_requests(self):
        for objective in ('Perform differential gene expression analysis',
                          'Find differentially expressed genes',
                          'Differential expression of treatment versus control',
                          'Identify DEGs',
                          'Detect up-regulated genes'):
            with self.subTest(objective=objective):
                self.assertEqual(routing.route(objective)['kind'],'review_required')
        self.assertEqual(routing.route('Differential gene expression analysis and GSEA')['kind'],'unsupported_combination')

    def test_nonbulk_and_general_still_work(self):
        for objective in ('Single-cell differential expression by cluster',
                          'scRNA-seq find differentially expressed genes',
                          'Microarray differential expression with limma',
                          'Perform PCA and clustering',
                          'GSEA on a ranked gene list'):
            with self.subTest(objective=objective):
                self.assertEqual(routing.route(objective)['kind'],'general')

    def test_no_queue_or_repeat_without_reviewed_route(self):
        objective='Perform differential gene expression analysis'
        self.store.update_project(self.owner,self.pid,'Test',objective)
        with self.assertRaisesRegex(ValueError,'raw suffix'):
            routing.submit(self.store,self.owner,self.pid,[],'standard',0)
        self.assertEqual(self.store.list_jobs(self.owner),[])
        old=self.store.submit(self.owner,self.pid,[],'standard',0)
        self.store.cancel(self.owner,old['id'])
        with self.assertRaisesRegex(ValueError,'retry preserves'):
            routing.submit(self.store,self.owner,self.pid,[],'standard',0,old['id'])
        self.save()
        job=review.queue(self.store,self.owner,self.pid,'tissue_CoV2','tissue_mock',[],'standard',0)
        self.assertEqual(job['objective'],'DESeq2 verified two-group: tissue_CoV2 vs tissue_mock')

    def test_full_matrix_not_preview(self):
        import gzip
        self.store.delete_input(self.owner,self.pid,'counts.csv.gz')
        cols=[f'MW{i+1}_{t}_{c}_{r}' for i,(t,c,r) in enumerate(
            (t,c,r) for t in ('cornea','limbus','sclera') for c in ('mock','CoV2') for r in range(1,4))]
        header='Gene,'+','.join(cols)+'\n'
        data=header+''.join(f'g{i},'+','.join(str((i+j)%101) for j in range(18))+'\n' for i in range(27946))
        self.store.upload(self.owner,self.pid,'eye.csv.gz',gzip.compress(data.encode()))
        table=review.inspect(self.store,self.owner,self.pid)['tables'][0]
        self.assertTrue(table['complete'])
        self.assertEqual(table['rows'],27946)
        self.assertEqual(table['integer_columns'],cols)
        self.assertEqual(table['raw_labeled'],[])
        selection=dict(file='eye.csv.gz',sheet='table',id='Gene',columns=cols[:6],raw_counts_reviewed=True)
        rows=[dict(sample_id=c,condition='mock' if i<3 else 'CoV2',biological_unit='synthetic_'+str(i)) for i,c in enumerate(cols[:6])]
        review.save(self.store,self.owner,self.pid,selection,rows,True,False,'Synthetic test-only independent count data')
        job=review.queue(self.store,self.owner,self.pid,'CoV2','mock',[],'standard',0)
        self.assertEqual(job['objective'],'DESeq2 verified two-group: CoV2 vs mock')

    def test_api_backend_version(self):
        from backend.workspace_app import app
        self.assertEqual(app.version,'2.23.1')
