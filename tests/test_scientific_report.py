import gzip
import tempfile
import unittest
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch
from backend.services import scientific_report as report
from backend.routers import dynamic
from test_single_cell_results import state as single_state

class ReportTests(unittest.TestCase):
    def test_deseq_summary_and_escape(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);t=p/'deseq2_results.tsv'
            t.write_text('gene_id\tlog2FoldChange\tpadj\n<script>bad</script>\t2\t0.01\nB\t-2\t0.02\nC\t1\t0.2\nD\tNA\tNA\n')
            fig=p/'volcano.png';fig.write_bytes(b'\x89PNG\r\n\x1a\n')
            h=report.render('dynamic','a'*32,'GSE1','<script>alert(1)</script>',{'test':'<img src=x>'},[('Results',{},[(t.name,t),(fig.name,fig)])]).decode()
            self.assertIn('SHA-256',h);self.assertIn('data:image/png;base64,',h)
            self.assertIn('&lt;script&gt;alert(1)&lt;/script&gt;',h)
            self.assertNotIn('<script>',h);self.assertIn('Selected (FDR &lt; 0.05',h)
            self.assertIn('<td>3</td><td>2</td><td>1</td><td>1</td>',h)
            self.assertIn('not independently scientifically validated',h)
    def test_methylation_gzip_and_bad_ids(self):
        data=gzip.compress(b'probe_id\tdelta_beta\tp_adjusted\n001\t0.2\t0.01\n002\t-0.05\t0.01\n')
        text=report.tabular(data,'differential_methylation.tsv.gz')
        self.assertIn('<td>2</td><td>1</td><td>1</td><td>0</td>',text)
        bad=b'gene_id\tlog2FoldChange\tpadj\nA\t1\t0.01\nA\t2\t0.01\n'
        self.assertIn('totals withheld',report.tabular(bad,'deseq2_results.tsv'))
        with patch.object(report,'MAX_ROWS',1):
            self.assertIn('full metrics withheld',report.tabular(data,'differential_methylation.tsv.gz'))
    def test_dynamic_report_and_extensions(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);p=root/'previous'/'report';p.mkdir(parents=True)
            (p/'cluster_assignments.tsv').write_text('cell_id\tcluster\n001\t0\n002\t1\n')
            state=single_state()
            marker=root/'markers_v28'/('b'*32)/'output';marker.mkdir(parents=True);(marker/'markers.tsv').write_text('cluster\tgene_id\n0\tA\n')
            dynamic.sc_results.write_json(root/'markers_v28'/'state.json',{'status':'completed','job_id':'b'*32,'files':['markers.tsv']})
            before=(p/'cluster_assignments.tsv').read_bytes()
            with patch.object(dynamic,'completed_run',return_value=(root,state)):
                response=dynamic.create_science_report(dynamic.ScienceReportRequest(family='dynamic',run_id='a'*32))
                self.assertIn(b'Marker genes',response.body);self.assertIn(b'markers.tsv',response.body);self.assertIn(b'cell counts',response.body)
                self.assertIn('attachment',response.headers['content-disposition'])
                self.assertEqual((p/'cluster_assignments.tsv').read_bytes(),before)
                no_ext=dynamic.create_science_report(dynamic.ScienceReportRequest(family='dynamic',run_id='a'*32,include_extensions=False))
                self.assertNotIn(b'markers.tsv',no_ext.body)
            self.assertTrue(dynamic.executor.LOCK.acquire(blocking=False));dynamic.executor.LOCK.release()
    def test_methylation_family_and_incomplete_gate(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'methods.txt';p.write_text('Reviewed beta method')
            with patch.object(dynamic.methylation,'status',return_value={'status':'completed','configuration':{'accession':'GSE1','control':'C','treatment':'T'},'files':['methods.txt']}),patch.object(dynamic.methylation,'product',return_value=p):
                r=dynamic.create_science_report(dynamic.ScienceReportRequest(family='methylation',run_id='a'*32));self.assertIn(b'T vs C',r.body)
            with patch.object(dynamic.multiome,'status',return_value={'status':'running'}):
                with self.assertRaises(dynamic.HTTPException) as exc:dynamic.create_science_report(dynamic.ScienceReportRequest(family='multiome',run_id='a'*32))
                self.assertEqual(exc.exception.status_code,409)
    def test_backend_import_without_sklearn(self):
        code="""import builtins
original=builtins.__import__
def guarded(name,*a,**k):
 if name.split('.')[0]=='sklearn': raise ModuleNotFoundError('simulated absent sklearn')
 return original(name,*a,**k)
builtins.__import__=guarded
from backend.routers import dynamic
print('backend import OK')
"""
        p=subprocess.run([sys.executable,'-c',code],capture_output=True,text=True,timeout=60)
        self.assertEqual(p.returncode,0,p.stderr)
        self.assertIn('backend import OK',p.stdout)
