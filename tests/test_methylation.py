import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
from backend.services import methylation_input as mi
from backend.services import methylation_jobs as jobs
from backend.routers import dynamic

META='sample_id\tcondition\tbiological_unit\n'+'\n'.join(f'S{i}\t{"A" if i<3 else "B"}\tU{i}' for i in range(6))+'\n'
BETA='probe_id\tS0\tS1\tS2\tS3\tS4\tS5\n001\t0\t.1\t.2\t.8\t.9\t1\n002\t.7\t.8\t.9\t.1\t.2\t.3\n003\tNA\t.1\t.2\t.3\t.4\t.5\n004\t.5\t.5\t.5\t.5\t.5\t.5\n'
def inputs(root):
    b=root/'beta.tsv.gz';m=root/'sample_metadata.tsv'
    with gzip.open(b,'wt') as f:f.write(BETA)
    m.write_text(META);return b,m

class MethylationTests(unittest.TestCase):
    def test_preprocess(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);b,m=inputs(root);out=root/'out';out.mkdir()
            self.assertEqual(mi.inspect(b,m)['groups'],{'A':3,'B':3})
            q=mi.prepare(b,m,out,'B','A')
            self.assertEqual((q['retained_probes'],q['missing_probe_exclusions'],q['constant_after_clip_exclusions'],q['clipped_values_for_m_transform']),(2,1,1,2))
            x=pd.read_csv(out/'beta.tsv.gz',sep='\t',dtype={'probe_id':str})
            self.assertEqual(x.probe_id.tolist(),['001','002']);self.assertEqual(x.iloc[0,-1],1)
    def test_invalid_beta_and_design(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);b,m=inputs(root);out=root/'out';out.mkdir()
            m.write_text(META.replace('U3','U0'))
            with self.assertRaises(ValueError):mi.prepare(b,m,out,'B','A')
            m.write_text(META)
            with gzip.open(b,'wt') as f:f.write(BETA.replace('.8\t.9\t1','.8\t.9\t2'))
            with self.assertRaises(ValueError):mi.prepare(b,m,out,'B','A')
    def test_job_and_audit(self):
        class ImmediateThread:
            def __init__(self,target,args,daemon):self.target=target;self.args=args
            def start(self):self.target(*self.args)
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);b,m=inputs(root);original=b.read_bytes();runs=root/'runs'
            def execute(inp,previous,script,out,log,**kwargs):
                if script.suffix=='.py':mi.prepare(inp/'matrix.tsv.gz',inp/'sample_metadata.tsv',out,'B','A')
                else:
                    x=pd.read_csv(previous/'preprocess'/'beta.tsv.gz',sep='\t',dtype={'probe_id':str})
                    a=x.iloc[:,1:4].to_numpy();b=x.iloc[:,4:].to_numpy()
                    mv=lambda y:np.log2(np.clip(y,1e-6,1-1e-6)/(1-np.clip(y,1e-6,1-1e-6)))
                    res=pd.DataFrame({'probe_id':x.probe_id,'mean_beta_control':a.mean(1),'mean_beta_treatment':b.mean(1),'delta_beta':b.mean(1)-a.mean(1),'delta_M':mv(b).mean(1)-mv(a).mean(1),'moderated_t':[2.,-3.],'p_value':[.02,.01],'p_adjusted':[.02,.02]})
                    res.to_csv(out/'differential_methylation.tsv.gz',sep='\t',index=False)
                    for n in ('volcano.png','pca.png','heatmap.png'):(out/n).write_bytes(b'\x89PNG\r\n\x1a\n')
                    for n in ('pca_scores.tsv','methods.txt','session_info.txt'):(out/n).write_text('mock')
                return 0,'ok'
            with patch.object(jobs,'ROOT',runs),patch.object(jobs,'pick',return_value=(b,m)),patch.object(jobs.threading,'Thread',ImmediateThread),patch.object(jobs.ex,'preflight',return_value='sha256:base'),patch.object(jobs.ex,'docker_execute',side_effect=execute):
                with self.assertRaises(ValueError):jobs.start('GSE123','','beta.tsv.gz','sample_metadata.tsv','B','A','reviewed',False)
                s=jobs.start('GSE123','','beta.tsv.gz','sample_metadata.tsv','B','A','reviewed',True);rid=s['run_id']
                self.assertEqual(jobs.status(rid)['status'],'completed',jobs.status(rid))
                self.assertEqual(jobs.status(rid)['numerical_checks']['tested_probes'],2)
                self.assertEqual(b.read_bytes(),original)
                self.assertIsNone(jobs.product(rid,'../state.json'))
                self.assertTrue(Path(dynamic.methylation_file(rid,'volcano.png').path).is_file())
                o=jobs.product(rid,'differential_methylation.tsv.gz');res=pd.read_csv(o,sep='\t',dtype={'probe_id':str});res['delta_beta']=0;res.to_csv(o,sep='\t',index=False)
                with self.assertRaises(ValueError):jobs.audit(runs/rid)
            self.assertTrue(jobs.ex.LOCK.acquire(blocking=False));jobs.ex.LOCK.release()
    def test_limma_script_uses_m_values_and_beta_means(self):
        p=Path(jobs.__file__).with_name('methylation_limma.R').read_text()
        self.assertIn('lmFit(m,design)',p);self.assertIn('eBayes(fit)',p);self.assertIn('delta_beta=bt-bc',p)
