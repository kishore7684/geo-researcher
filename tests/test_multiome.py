import tempfile
import importlib.util
import unittest
from pathlib import Path
from unittest.mock import patch
import shutil
import numpy as np
import pandas as pd
from scipy import sparse
from backend.services import multiome_math as mm
from backend.services import multiome_jobs as jobs

EXAMPLE=Path(jobs.__file__).parents[2]/'examples'/'multiome_smoke'

class MultiomeTests(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec("sklearn"), "Optional host scikit-learn; Docker execution unaffected")
    def test_sparse_and_pairing(self):
        p=EXAMPLE
        a,peaks,cells=mm.load_modality([p/x for x in mm.REQUIRED],'atac')
        r,genes,rc=mm.load_modality([p/x for x in mm.RNA],'rna')
        ix=mm.paired_order(cells,rc)
        self.assertEqual(ix[0],39);self.assertEqual(a.shape,(40,60))
        x,y,q,pk,gk=mm.preprocess(a,peaks,cells,r[ix],genes,2,2,2)
        lsi,idf=mm.lsi(x);rp,selected=mm.rna_pca(y)
        joint=mm.integrate(lsi,rp)
        self.assertEqual(joint.shape[0],40);self.assertTrue(np.isfinite(joint).all())
        self.assertAlmostEqual(np.mean(np.sum(mm.standardized(rp)**2,axis=1)),1)
        with self.assertRaises(ValueError):mm.paired_order(cells,rc[:-1]+['OTHER'])
    def test_bad_duplicate_coordinates(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'a.mtx').write_text('%%MatrixMarket matrix coordinate integer general\n2 2 2\n1 1 2\n1 1 3\n')
            (p/'p.tsv').write_text('chr1\t0\t10\nchr1\t10\t20\n');(p/'b.tsv').write_text('A\nB\n')
            with self.assertRaises(ValueError):mm.load_modality([p/'a.mtx',p/'p.tsv',p/'b.tsv'],'atac')
    @unittest.skipUnless(importlib.util.find_spec("sklearn"), "Optional host scikit-learn; Docker execution unaffected")
    def test_tfidf_formula(self):
        x=sparse.csr_matrix([[1,2,0],[1,0,2],[0,2,1],[1,1,1],[0,1,1]],dtype=float)
        z,idf=mm.lsi(x)
        np.testing.assert_allclose(idf,np.log1p(5/np.array([3,4,4])))
        self.assertTrue(np.isfinite(z).all())
    def test_job_and_audit(self):
        class Immediate:
            def __init__(self,target,args,daemon):self.target=target;self.args=args
            def start(self):self.target(*self.args)
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);runs=root/'runs'
            paths={'atac':[EXAMPLE/x for x in mm.REQUIRED],'rna':[EXAMPLE/x for x in mm.RNA]}
            def execute(inputs,previous,script,out,log,**kw):
                a,peaks,cells=mm.load_modality([inputs/x for x in mm.REQUIRED],'atac')
                r,genes,rc=mm.load_modality([inputs/x for x in mm.RNA],'rna')
                a,r,q,pk,gk=mm.preprocess(a,peaks,cells,r[mm.paired_order(cells,rc)],genes,2,2,2)
                ids=q.loc[q.retained,'cell_id'].tolist();q.to_csv(out/'cell_qc.tsv',sep='\t',index=False)
                e=pd.DataFrame({'cell_id':ids})
                for mode in ('atac','rna','integrated'):
                    e[mode+'_umap1']=0.;e[mode+'_umap2']=1.;e[mode+'_cluster']='0'
                    (out/(mode+'_umap.png')).write_bytes(b'\x89PNG\r\n\x1a\n')
                e.to_csv(out/'cell_embeddings.tsv',sep='\t',index=False)
                for n in ('lsi_scores.tsv.gz','rna_pca.tsv.gz'):pd.DataFrame({'cell_id':ids,'C1':1.}).to_csv(out/n,sep='\t',index=False)
                for n in ('peak_qc.tsv.gz','rna_pca_genes.tsv','multiome_methods.json','latent_embeddings.h5ad'):(out/n).write_bytes(b'test')
                return 0,'ok'
            with patch.object(jobs,'ROOT',runs),patch.object(jobs,'pick',return_value=paths),patch.object(jobs.threading,'Thread',Immediate),patch.object(jobs.ex,'preflight',return_value='sha256:base'),patch.object(jobs.DependencyManager,'ensure',return_value='sha256:dep'),patch.object(jobs.ex,'docker_execute',side_effect=execute):
                with self.assertRaises(ValueError):jobs.start('GSE000000','',True,2,2,2,'synthetic',True,False)
                s=jobs.start('GSE000000','',True,2,2,2,'synthetic',True,True);rid=s['run_id']
                self.assertEqual(jobs.status(rid)['status'],'completed',jobs.status(rid))
                self.assertEqual(jobs.status(rid)['numerical_checks']['retained_cells'],40)
                self.assertIsNone(jobs.product(rid,'../state.json'))
                self.assertTrue(jobs.product(rid,'latent_embeddings.h5ad').is_file())
            self.assertTrue(jobs.ex.LOCK.acquire(blocking=False));jobs.ex.LOCK.release()
