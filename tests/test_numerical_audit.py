import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy.special import ndtr
from backend.services.numerical_audit import audit, safe_audit, bh, compare_reference
from backend.routers.dynamic import safe_product

class NumericalAuditTests(unittest.TestCase):
    def fixture(self,root):
        pre=root/'previous'/'preprocess'; ana=root/'previous'/'analysis'; inp=root/'inputs'
        pre.mkdir(parents=True); ana.mkdir(); inp.mkdir()
        columns=['a','b','c','d']
        (pre/'qc.json').write_text(json.dumps({'source':{'columns':columns}}))
        (inp/'sample_metadata.tsv').write_text('sample_id\tcondition\tbiological_unit\na\tA\tu1\nb\tA\tu2\nc\tB\tu3\nd\tB\tu4\n')
        pd.DataFrame([['g1',3,4,9,10],['g2',9,10,3,4],['g3',4,4,4,4],['low',0,1,0,2]],columns=['gene_id']+columns).to_csv(pre/'counts.tsv',sep='\t',index=False)
        p=2*ndtr(-np.abs([4.,-3.,.5]))
        df=pd.DataFrame({'gene_id':['g1','g2','g3'],'baseMean':[5,5,4],'log2FoldChange':[2,-1.5,.25],
                         'lfcSE':[.5,.5,.5],'stat':[4,-3,.5],'pvalue':p,'padj':bh(p)})
        df.to_csv(ana/'deseq2_results.tsv',sep='\t',index=False)
        return df,ana
    def test_actual_audit(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); df,ana=self.fixture(root)
            a=audit(root,'DESeq2 verified two-group: B vs A')
            self.assertEqual(a['status'],'passed')
            self.assertEqual(a['metrics']['significant'],2)
            self.assertEqual(a['metrics']['input_genes'],4)
            df.loc[0,'padj']=.9
            df.to_csv(ana/'deseq2_results.tsv',sep='\t',index=False)
            self.assertEqual(audit(root,'DESeq2 verified two-group: B vs A')['status'],'failed')
    def test_missing_gene_fails(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); df,ana=self.fixture(root)
            df.iloc[1:].to_csv(ana/'deseq2_results.tsv',sep='\t',index=False)
            self.assertEqual(audit(root,'DESeq2 verified two-group: B vs A')['status'],'failed')
    def test_missing_file_unavailable(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(safe_audit(Path(d),'DESeq2 verified two-group: B vs A')['status'],'unavailable')
            self.assertEqual(audit(Path(d),'custom')['status'],'not_applicable')
    def test_reference(self):
        a=pd.DataFrame({'gene_id':['a','b','c'],'log2FoldChange':[1.,-2.,3.]})
        b=pd.DataFrame({'id':['c','b','a','extra'],'effect':[-3.,2.,-1.,4.]})
        m,match=compare_reference(a,b,'id','effect',True)
        self.assertEqual(m['matched'],3)
        self.assertEqual(m['direction_agreement'],1.)
        self.assertAlmostEqual(m['pearson'],1.)
        with self.assertRaises(ValueError): compare_reference(a,pd.concat([b,b]),'id','effect')
    def test_product_rejects_symlink(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); root=p/'run'; stage=root/'previous'/'analysis'
            stage.mkdir(parents=True); good=stage/'methods.txt'; good.write_text('ok')
            self.assertEqual(safe_product(root,'analysis','methods.txt'),good)
            bad=stage/'pca.png'; bad.symlink_to(good)
            self.assertIsNone(safe_product(root,'analysis','pca.png'))
    def test_bh_missing_independent_filter(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); df,ana=self.fixture(root)
            df.loc[2,'padj']=np.nan
            df.loc[:1,'padj']=bh(df.loc[:1,'pvalue'])
            df.to_csv(ana/'deseq2_results.tsv',sep='\t',index=False,na_rep='NA')
            self.assertEqual(audit(root,'DESeq2 verified two-group: B vs A')['status'],'passed')
