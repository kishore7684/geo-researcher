import unittest
from unittest.mock import patch
from backend.services import workspace_objective as routing
from backend.services import workspace_count_review as review
from backend.services import workspace_queue as wq, dynamic_executor as ex
from backend.services.execution_state import save
import test_workspace_count_review as fixtures

class CustomTests(unittest.TestCase):
    setUp=fixtures.ReviewTests.setUp
    save=fixtures.ReviewTests.save
    def test_custom_create_and_reviewed_queue(self):
        self.store.update_project(self.owner,self.pid,'Local experiment','do DESeq, edgeR, pathway/GSEA',accession='')
        self.assertEqual(self.store.project(self.owner,self.pid)['accession'],'')
        self.save()
        job=review.queue(self.store,self.owner,self.pid,'tissue_CoV2','tissue_mock',[],'standard',0)
        self.assertEqual(job['accession'],'')
        self.assertEqual(job['objective'],'DESeq2 verified two-group: tissue_CoV2 vs tissue_mock')
        claimed=self.store.claim()
        def worker(root,state,source,metadata,plan):
            self.assertEqual(state['accession'],'')
            self.assertEqual(metadata['accession'],'')
            self.assertTrue((source/'counts.csv.gz').exists())
            save(root,state,status='executed_unvalidated')
            ex.ACTIVE.discard(job['id']);ex.LOCK.release()
        self.assertTrue(ex.LOCK.acquire(blocking=False))
        with patch.object(ex,'worker',side_effect=worker):wq.Queue(self.store).run(claimed)
        self.assertEqual(self.store.job(self.owner,job['id'])['status'],'executed_unvalidated')

    def test_optional_create_and_update(self):
        p=self.store.create_project(self.owner,'Private experiment','','Inspect files')
        self.assertEqual(p['accession'],'')
        self.store.update_project(self.owner,p['id'],'Local','Inspect')
        self.assertEqual(self.store.project(self.owner,p['id'])['accession'],'')
        with self.assertRaises(ValueError):self.store.update_project(self.owner,p['id'],'Local','Inspect','not an accession')
        self.store.update_project(self.owner,p['id'],'GEO','Inspect','gse164073')
        self.assertEqual(self.store.project(self.owner,p['id'])['accession'],'GSE164073')

    def test_admission_and_retry(self):
        self.store.update_project(self.owner,self.pid,'Bulk','do DESeq, edgeR, pathway/GSEA')
        with self.assertRaisesRegex(ValueError,'reviewed count'):
            routing.submit(self.store,self.owner,self.pid,[],'standard',0)
        self.assertEqual(self.store.list_jobs(self.owner),[])
        old=self.store.submit(self.owner,self.pid,[],'standard',0)
        self.store.cancel(self.owner,old['id'])
        self.store.update_project(self.owner,self.pid,'Local','Inspect count matrix','')
        with self.assertRaisesRegex(ValueError,'retry preserves'):
            routing.submit(self.store,self.owner,self.pid,[],'standard',0,old['id'])
        job=routing.submit(self.store,self.owner,self.pid,[],'standard',0)
        self.assertEqual(job['accession'],'')
        self.store.cancel(self.owner,job['id'])
        self.store.update_project(self.owner,self.pid,'Changed','Inspect','GSE123')
        retry=routing.submit(self.store,self.owner,self.pid,[],'standard',0,job['id'])
        self.assertEqual(retry['accession'],'')
        self.assertEqual(retry['input_hashes'],job['input_hashes'])

    def test_explicit_route_and_ownership(self):
        self.save()
        self.store.update_project(self.owner,self.pid,'Bulk','DESeq2 verified two-group: tissue_CoV2 vs tissue_mock')
        self.assertEqual(routing.route('DESeq2 verified two-group: tissue_CoV2 vs tissue_mock')['kind'],'verified_deseq2')
        with self.assertRaises(FileNotFoundError):routing.submit(self.store,self.other,self.pid,[],'standard',0)
        job=routing.submit(self.store,self.owner,self.pid,[],'standard',0)
        self.assertEqual(job['accession'],'GSE123')
        self.assertTrue(routing.route('Run DESeq2')['blocked'])
        self.assertTrue(routing.route('Run edgeR')['blocked'])
        self.assertFalse(routing.route('Compute PCA and cluster cells')['blocked'])
