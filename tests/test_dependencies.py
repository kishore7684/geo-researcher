import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
from backend.services.dependency_manager import (DependencyManager, DependencyApprovalRequired,
    validate_profiles, required_profiles, reject_install_commands, error_profile, recipe_key,dockerfile)

class DependencyTests(unittest.TestCase):
    def test_detection(self):
        self.assertEqual(required_profiles('import scanpy as sc\nfrom arboreto.algo import grnboost2\nimport numpy','python'),{'single_cell','grn'})
        self.assertEqual(required_profiles('import importlib\nimportlib.import_module("gseapy")','python'),{'enrichment'})
        self.assertEqual(required_profiles('library(minfi); pheatmap::pheatmap(x)','r'),{'r_methylation','r_visualization'})
        self.assertEqual(required_profiles('import pandas\nimport os','python'),set())
        self.assertEqual(error_profile("ModuleNotFoundError: No module named 'scanpy'"),{'single_cell'})
    def test_reject_install_and_unknown_profile(self):
        for code in ('!pip install scanpy','subprocess.run("pip install scanpy")','BiocManager::install("minfi")'):
            with self.assertRaises(ValueError):reject_install_commands(code)
        with self.assertRaises(ValueError):validate_profiles(['scanpy; rm -rf /'])
        with self.assertRaises(ValueError):dockerfile('malicious:latest','sha256:1',['grn'])
    def test_recipe_key(self):
        self.assertEqual(recipe_key('a',['grn','single_cell']),recipe_key('a',['single_cell','grn']))
        self.assertNotEqual(recipe_key('a',['grn']),recipe_key('b',['grn']))
        recipe=dockerfile('geo-dynamic:0.1','sha256:a',['single_cell','r_visualization'])
        self.assertIn('scanpy[leiden]==1.11.5',recipe)
        self.assertIn('--only-binary=:all:',recipe)
        self.assertIn('EnhancedVolcano',recipe)
    def test_approval_gate_no_docker(self):
        with tempfile.TemporaryDirectory() as d,patch('backend.services.dependency_manager.inspect_image') as inspect:
            manager=DependencyManager('geo-dynamic:0.1','sha256:base',[],Path(d))
            with self.assertRaises(DependencyApprovalRequired):manager.ensure({'single_cell'})
            inspect.assert_not_called()
    def test_cached_image(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); manager=DependencyManager('geo-dynamic:0.1','sha256:base',['single_cell'],root)
            key=recipe_key('sha256:base',['single_cell'])
            with patch('backend.services.dependency_manager.inspect_image',side_effect=[{'id':'sha256:base'},{'id':'sha256:dep','label':key}]),patch('backend.services.dependency_manager.subprocess.run',return_value=SimpleNamespace(returncode=0)) as calls:
                self.assertEqual(manager.ensure({'single_cell'}),'sha256:dep')
                self.assertEqual(manager.ensure({'single_cell'}),'sha256:dep')
                self.assertEqual(calls.call_count,1) # freeze only
                self.assertTrue(manager.records[0]['reused'])
    def test_build_uses_empty_context_and_image_id(self):
        with tempfile.TemporaryDirectory() as d:
            manager=DependencyManager('geo-dynamic:0.1','sha256:base',['grn'],Path(d))
            key=recipe_key('sha256:base',['grn'])
            commands=[]
            def run(cmd,**kwargs):
                commands.append(cmd)
                if cmd[1]=='build':
                    ctx=Path(cmd[-1]); self.assertEqual([p.name for p in ctx.iterdir()],['Dockerfile'])
                    self.assertIn('arboreto==0.1.6',(ctx/'Dockerfile').read_text())
                    self.assertNotIn('--mount',cmd)
                return SimpleNamespace(returncode=0)
            with patch('backend.services.dependency_manager.inspect_image',side_effect=[{'id':'sha256:base'},None,{'id':'sha256:dep','label':key}]),patch('backend.services.dependency_manager.subprocess.run',side_effect=run):
                self.assertEqual(manager.ensure({'grn'}),'sha256:dep')
                self.assertEqual(commands[0][1],'build')
                self.assertIn('--network',commands[1])
                self.assertIn('none',commands[1])
                self.assertIn('sha256:dep',commands[1])
                self.assertFalse(manager.records[0]['reused'])

class WorkerDependencyTests(unittest.TestCase):
    def worker(self,approved):
        from backend.services import dynamic_executor as ex
        from backend.services.execution_state import read_state
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); source=root/'src'; source.mkdir(); run=root/'run';run.mkdir()
            (source/'input.tsv').write_text('gene_id\tx\ny\t1\n')
            state={'run_id':'test','accession':'GSE123','objective':'custom single cell','status':'queued','completed':0,'total':4,'steps':[],'dependency_profiles':approved}
            images=[]
            def gen(prompt,path):
                if prompt.startswith('CURRENT stage: analysis:'):
                    return {'action':'run','language':'python','code':'import scanpy','reason':'analysis'}
                return {'action':'run','language':'python','code':'print(1)','reason':'stage'}
            def runner(inp,prev,script,out,log,**kwargs):
                images.append((script.stem,kwargs.get('image')))
                (out/'data.txt').write_text('output')
                return 0,'ok'
            key=recipe_key('sha256:base',['single_cell'])
            def inspect(tag):
                return {'id':'sha256:base'} if tag=='geo-dynamic:0.1' else {'id':'sha256:dep','label':key}
            with patch.object(ex,'preflight',return_value='sha256:base'),patch.object(ex,'generate',side_effect=gen),patch.object(ex,'docker_execute',side_effect=runner),patch('backend.services.dependency_manager.inspect_image',side_effect=inspect),patch('backend.services.dependency_manager.subprocess.run',return_value=SimpleNamespace(returncode=0)):
                ex.LOCK.acquire()
                ex.worker(run,state,source,{}, {})
            return read_state(run),images
    def test_worker_uses_profile_image_after_detection(self):
        state,images=self.worker(['single_cell'])
        self.assertEqual(state['status'],'executed_unvalidated')
        self.assertEqual(images,[('preprocess',None),('analysis','sha256:dep'),('report','sha256:dep')])
        self.assertEqual(state['dependency_environments'][0]['profiles'],['single_cell'])
    def test_worker_stops_unapproved(self):
        state,images=self.worker([])
        self.assertEqual(state['status'],'blocked')
        self.assertEqual(images,[('preprocess',None)])
        self.assertIn('single_cell',state['error'])

class BinaryInputTests(unittest.TestCase):
    def test_h5ad_bounded_preview(self):
        from backend.services.dataset_inspector import candidates, inspect_file
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'sample.h5ad';p.write_bytes(b'\x89HDF\r\n\x1a\n'+b'\x00'*50)
            self.assertEqual(candidates(Path(d)),[p])
            self.assertEqual(inspect_file(p)['format'],'HDF5 container')
