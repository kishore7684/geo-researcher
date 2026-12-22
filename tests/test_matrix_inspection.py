import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from backend.services.matrix_inspection import inspect_matrix, requested_inspection, selected_file, script_for

class MatrixInspectionTests(unittest.TestCase):
    def test_wide_gzip_with_implicit_index_header(self):
        with tempfile.TemporaryDirectory() as root:
            p=Path(root)/'data.txt.gz'
            with gzip.open(p,'wt') as f:
                f.write('\t'.join('c'+str(i) for i in range(1422))+'\n')
                f.write('g1\t'+'\t'.join(['0.5']*1422)+'\n')
                f.write('g2\t'+'\t'.join(['0']*1422)+'\n')
            r=inspect_matrix(p)
            self.assertEqual(r['candidate_matrix_shape'],[2,1422])
            self.assertEqual(r['statistics_excluding_first_data_field']['fractional'],1422)
            self.assertTrue(r['scan_complete'])
            self.assertEqual(r['orientation'],'unverified')
            self.assertEqual(r['expression_units'],'unverified')
    def test_invalid_values_and_truncated_scan(self):
        with tempfile.TemporaryDirectory() as root:
            p=Path(root)/'data.tsv'
            p.write_text('gene\tx\ty\nz\tNA\t-3\nz\tInf\tbad\n')
            r=inspect_matrix(p)
            self.assertEqual(r['duplicate_first_column_values'],1)
            self.assertEqual(r['statistics_excluding_first_data_field'],dict(numeric=1,missing=1,non_numeric=1,non_finite=1,negative=1,fractional=0,zero=0))
            with patch('backend.services.matrix_inspection.MAX_ROWS',1):
                self.assertFalse(inspect_matrix(p)['scan_complete'])
    def test_explicit_route_and_select(self):
        self.assertFalse(requested_inspection('inspect and run clustering'))
        self.assertTrue(requested_inspection('Inspection only: data.txt.gz'))
        self.assertEqual(selected_file('Inspection only: data.txt.gz',[{'name':'data.txt.gz'}]),'data.txt.gz')
        with self.assertRaises(ValueError): selected_file('Inspection only: ../data.txt.gz',[{'name':'data.txt.gz'}])
        compile(script_for('data.txt.gz'),'<generated>','exec')
    def test_worker_only_one_stage(self):
        from backend.services import dynamic_executor as ex
        from backend.services.execution_state import read_state
        with tempfile.TemporaryDirectory() as root:
            root=Path(root); source=root/'src'; source.mkdir(); run=root/'run'; run.mkdir()
            (source/'input.tsv').write_text('gene_id\tx\ny\t1\n')
            state={'run_id':'test','accession':'GSE123','objective':'Inspection only: input.tsv','status':'queued','completed':0,'total':4,'steps':[]}
            def runner(inp,prev,script,out,log,**kwargs):
                self.assertIn('inspect_matrix',script.read_text())
                (out/'matrix_inspection.json').write_text(json.dumps(inspect_matrix(inp/'input.tsv')))
                return 0,'ok'
            with patch.object(ex,'preflight',return_value='sha256:base'),patch.object(ex,'generate') as llm,patch.object(ex,'docker_execute',side_effect=runner) as docker:
                ex.LOCK.acquire(); ex.worker(run,state,source,{}, {})
                llm.assert_not_called(); docker.assert_called_once()
            result=read_state(run)
            self.assertEqual(result['status'],'executed_unvalidated')
            self.assertEqual(result['completed'],2)
            self.assertEqual(result['total'],2)
            self.assertTrue((run/'previous/preprocess/matrix_inspection.json').is_file())
