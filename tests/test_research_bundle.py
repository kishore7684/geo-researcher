import io
import json
import hashlib
import tempfile
import unittest
import zipfile
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch
from backend.services import research_bundle as b
from backend.routers import dynamic
from fastapi import HTTPException

class BundleTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)/('a'*32);self.root.mkdir()
        self.state={'run_id':self.root.name,'status':'executed_unvalidated','steps':[{'stage':'analysis','attempt':2,'status':'passed_execution','script':'analysis_attempt_2\\script\\analysis.R','artifacts':[{'name':'results.tsv'}]}]}
        self.put('state.json',json.dumps(self.state))
        self.put('context.json','{}')
        self.put('analysis_attempt_2/script/analysis.R','print("ok")')
        self.put('analysis_attempt_2/execution.log','log')
        self.put('analysis_attempt_1/script/analysis.R','bad')
        self.put('previous/analysis/results.tsv','gene_id\tvalue\ng1\t1')
        self.put('inputs/counts.tsv','raw')
        self.put('dependencies_123456789abc_pip_freeze.txt','pandas==2')
    def put(self,n,data):
        p=self.root/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(data,encoding='utf-8')
    def export(self,inputs=False,logs=False):
        return zipfile.ZipFile(io.BytesIO(b.build(self.root,self.state,'dynamic',inputs,logs)))
    def test_snapshot_and_hashes(self):
        with self.export() as z:
            m=json.loads(z.read('manifest.json'))
            self.assertIn('analysis_attempt_2/script/analysis.R',z.namelist())
            self.assertNotIn('analysis_attempt_1/script/analysis.R',z.namelist())
            self.assertNotIn('inputs/counts.tsv',z.namelist())
            self.assertNotIn('analysis_attempt_2/execution.log',z.namelist())
            for item in m['files']:
                if item['included']:self.assertEqual(hashlib.sha256(z.read(item['path'])).hexdigest(),item['sha256'])
            self.assertEqual(next(i for i in m['files'] if i['path']=='inputs/counts.tsv')['sha256'],hashlib.sha256(b'raw').hexdigest())
    def test_opt_in_and_verifier(self):
        data=b.build(self.root,self.state,'dynamic',True,True)
        target=Path(self.tmp.name)/'bundle.zip';target.write_bytes(data)
        with zipfile.ZipFile(target) as z:
            self.assertEqual(z.read('inputs/counts.tsv'),b'raw')
            self.assertIn('analysis_attempt_2/execution.log',z.namelist())
            script=Path(self.tmp.name)/'verify.py';script.write_bytes(z.read('verify_bundle.py'))
        self.assertEqual(subprocess.run([sys.executable,str(script),str(target)],capture_output=True).returncode,0)
        with zipfile.ZipFile(target,'a') as z:z.writestr('unexpected','wrong')
        self.assertNotEqual(subprocess.run([sys.executable,str(script),str(target)],capture_output=True).returncode,0)
    def test_invalid_and_limits(self):
        with patch.object(b,'MAX_BYTES',10):
            with self.assertRaises(ValueError):self.export()
        self.state['steps'][0]['script']='../private'
        with self.assertRaises(ValueError):self.export()
        self.state['status']='running'
        with self.assertRaises(ValueError):self.export()
    def test_symlink_and_missing(self):
        p=self.root/'previous/analysis/results.tsv';p.unlink()
        with self.assertRaises(ValueError):self.export()
        try:p.symlink_to(self.root/'inputs/counts.tsv')
        except (OSError,NotImplementedError):self.skipTest('symlinks unavailable')
        with self.assertRaises(ValueError):self.export()
    def test_multiome_methylation(self):
        for f in ('methylation','multiome'):
            names=('methylation_input.py','methylation_limma.R') if f=='methylation' else ('multiome_math.py','multiome_script.py')
            for n in names:self.put('scripts/'+n,'code')
            self.put('output/result.tsv','data')
            with zipfile.ZipFile(io.BytesIO(b.build(self.root,{'status':'completed','files':['result.tsv']},f))) as z:
                self.assertIn('scripts/'+names[0],z.namelist())
                self.assertIn('previous/analysis/results.tsv' if f=='methylation' else 'output/result.tsv',z.namelist())
    def test_benchmark_and_api(self):
        self.put('benchmark.json','{}');self.put('reference.tsv.gz','ref');self.put('matched_records.tsv.gz','matches')
        s={'status':'inconclusive','files':['benchmark.json','reference.tsv.gz','matched_records.tsv.gz']}
        with zipfile.ZipFile(io.BytesIO(b.build(self.root,s,'benchmark'))) as z:
            self.assertNotIn('reference.tsv.gz',z.namelist());self.assertIn('matched_records.tsv.gz',z.namelist())
        req=dynamic.BundleRequest(family='dynamic',run_id=self.root.name,confirmed=True)
        with patch.object(dynamic,'completed_run',return_value=(self.root,self.state)):
            resp=dynamic.create_research_bundle(req)
            self.assertEqual(resp.media_type,'application/zip')
            self.assertTrue(zipfile.is_zipfile(io.BytesIO(resp.body)))
            req.confirmed=False
            with self.assertRaises(HTTPException):dynamic.create_research_bundle(req)
