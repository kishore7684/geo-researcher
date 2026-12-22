import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from backend.services import single_cell_results as sc
from backend.routers import dynamic
from backend.services import reviewed_single_cell as workflow

def state():
    image='sha256:'+'a'*64
    return {'status':'executed_unvalidated','accession':'GSE123','objective':'Reviewed single-cell counts: x.tsv | genes_by_cells | UMI | cells=3',
            'steps':[{'stage':name,'generator':'deterministic','status':'passed_execution','image_id':image} for name,_ in workflow.STAGES],
            'dependency_environments':[{'profiles':['single_cell'],'image_id':image}]}

def tables():
    return {'cluster_assignments.tsv':b'cell_id\tcluster\tumap1\tumap2\n001\t0\t-1\t0\n002\t1\t2\t1\n',
            'cluster_sizes.tsv':b'cluster\tn_cells\n0\t1\n1\t1\n',
            'cell_qc.tsv':b'cell_id\ttotal_counts\tn_genes_by_counts\tpct_ercc\tretained\n001\t12\t3\t5\tTrue\n002\t18\t4\t0\tTrue\n003\t0\t0\t0\tFalse\n',
            'qc_summary.json':json.dumps({'source_cells':3,'retained_cells':2,'retained_genes':4}).encode()}

class SingleCellResultTests(unittest.TestCase):
    def test_tables(self):
        cells,sizes,qc,summary,checks,joined=sc.dashboard_tables(tables())
        self.assertTrue(all(checks.values()))
        self.assertEqual(list(cells.cell_id),['001','002'])
        self.assertEqual(list(joined.total_counts),[12,18])
        self.assertEqual(int(qc.retained.sum()),2)
    def test_inconsistent_sizes_and_duplicate_ids(self):
        files=tables()
        files['cluster_sizes.tsv']=b'cluster\tn_cells\n0\t2\n1\t1\n'
        self.assertFalse(sc.dashboard_tables(files)[4]['Cluster sizes agree with assignments'])
        files['cluster_assignments.tsv']=b'cell_id\tcluster\tumap1\tumap2\n001\t0\t1\t1\n001\t1\t2\t2\n'
        with self.assertRaises(ValueError):sc.dashboard_tables(files)
    def test_bad_values(self):
        files=tables();files['cluster_assignments.tsv']=files['cluster_assignments.tsv'].replace(b'-1',b'NaN')
        with self.assertRaises(ValueError):sc.dashboard_tables(files)
    def test_route_preserves_methods_and_lazy_h5(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            for name,stage in sc.SC_PRODUCTS.items():
                p=root/'previous'/stage/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b'test')
            with patch.object(dynamic,'completed_run',return_value=(root,state())):
                manifest=dynamic.get_results('abc')
                self.assertEqual(manifest['result_kind'],'single_cell')
                self.assertIn('cluster_assignments.tsv',manifest['files'])
                self.assertNotIn('analyzed.h5ad',manifest['files'])
                self.assertEqual(manifest['large_files'],['analyzed.h5ad'])
                self.assertEqual(Path(dynamic.get_result_file('abc','methods.txt').path).parent.name,'report')
                with self.assertRaises(dynamic.HTTPException):dynamic.get_result_file('abc','../../state.json')
            bulk={'objective':'DESeq2','accession':'GSE1'}
            bulkfile=root/'previous'/'analysis'/'methods.txt';bulkfile.parent.mkdir();bulkfile.write_text('bulk')
            with patch.object(dynamic,'completed_run',return_value=(root,bulk)):
                self.assertEqual(Path(dynamic.get_result_file('abc','methods.txt').path).parent.name,'analysis')
    def test_requires_trusted_stage_and_pinned_image(self):
        bad=state();bad['steps'][0]['generator']='llm'
        self.assertFalse(sc.is_reviewed(bad))
        bad=state();bad['dependency_environments']=[]
        with self.assertRaises(ValueError):sc.locate_image(bad)
    def test_complete_marker_job_and_preserve_original(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); p=root/'previous'/'cluster'/'analyzed.h5ad';p.parent.mkdir(parents=True);p.write_bytes(b'original')
            class ImmediateThread:
                def __init__(self,target,args,daemon):self.target=target;self.args=args
                def start(self):self.target(*self.args)
            def run(inp,prev,script,out,log,**kwargs):
                self.assertEqual(prev,root/'previous')
                self.assertEqual(kwargs['image'],sc.locate_image(state()))
                for name in sc.MARKER_FILES:
                    (out/name).write_bytes(b'\x89PNG\r\n\x1a\n' if name.endswith('.png') else b'output')
                return 0,'ok'
            with patch.object(sc.threading,'Thread',ImmediateThread),patch.object(sc,'inspect_image',return_value={'id':sc.locate_image(state())}),patch.object(sc.ex,'docker_execute',side_effect=run) as exec_mock:
                sc.start_markers(root,state())
                result=sc.marker_status(root)
                self.assertEqual(result['status'],'completed')
                self.assertIsNotNone(sc.marker_product(root,result,'markers.tsv'))
                self.assertIsNone(sc.marker_product(root,result,'../state.json'))
                self.assertEqual(p.read_bytes(),b'original')
                self.assertEqual(sc.start_markers(root,state())['status'],'completed')
                self.assertEqual(exec_mock.call_count,1)
            self.assertTrue(sc.ex.LOCK.acquire(blocking=False));sc.ex.LOCK.release()
    def test_interrupted_job(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            folder=root/'markers_v28';folder.mkdir()
            (folder/'state.json').write_text('{"status":"running","files":[]}')
            self.assertEqual(sc.marker_status(root)['status'],'interrupted')
