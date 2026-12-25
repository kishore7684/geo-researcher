"""No live calls or Docker: test the independent expression QA oracle and wiring."""
import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from PIL import Image

from qa import expression_benchmark as exp
import run_bioinformatics_benchmark as bench
from backend.services import agent_runtime as agent, dynamic_executor as ex

def make_candidate(folder, reference, reverse_sign=False, bad=False):
    """Use an alternate PCA/correlation algorithm for fixture output."""
    folder=Path(folder)
    folder.mkdir(exist_ok=True)
    y=reference.log_cpm.T
    y=y-y.mean(axis=0)
    u,s,_=np.linalg.svd(y,full_matrices=False)
    coords=u[:,:2]*s[:2]
    if reverse_sign:coords[:,0]*=-1
    var=(s[:2]**2/np.sum(s**2)).reshape(2,1)
    actual=exp.Reference(reference.genes,reference.samples,reference.log_cpm.copy(),coords,var[:,0],np.corrcoef(reference.log_cpm.T))
    if bad:actual.log_cpm[0,0]+=1
    # Independent candidate serialization distinct from reference writer.
    for name,headers,rows,values in exp._table_specs(actual):
        with (folder/name).open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f,delimiter="\t")
            w.writerow(headers)
            for row,vals in zip(rows,values):w.writerow([row,*vals])
    for name in exp.PLOTS:
        image=Image.new("RGB",(240,180),"white");image.putpixel((20,20),(10,50,80));image.save(folder/name)

class ExpressionTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.raw=bench.fixture(42)
        self.genes,self.ref=exp.read_reference(self.raw,True)

    def test_offline_reference_and_svd(self):
        exp.self_test()
        self.assertEqual(self.ref.log_cpm.shape,(100,4))
        self.assertTrue(np.allclose((np.exp2(self.ref.log_cpm)-1).sum(axis=0),1e6))
        self.assertTrue(np.allclose(np.diag(self.ref.correlation),1))
        self.assertAlmostEqual(float(self.ref.scores.mean(axis=0)[0]),0,places=8)

    def test_sign_ambiguity_valid_and_wrong_numerics_rejected(self):
        out=self.root/"out"
        make_candidate(out,self.ref,reverse_sign=True)
        self.assertEqual(exp.compare_folder(out,self.ref),[])
        # Each artifact is independently verified.
        for name in exp.TABLES:
            make_candidate(out,self.ref)
            path=out/name
            rows=list(csv.reader(io.StringIO(path.read_text()),delimiter="\t"))
            rows[1][1]=str(float(rows[1][1])+0.5)
            with path.open("w",newline="") as f:csv.writer(f,delimiter="\t").writerows(rows)
            self.assertTrue(any(e.startswith(name+":") for e in exp.compare_folder(out,self.ref)),name)

    def test_identifier_order_and_invalid_png(self):
        out=self.root/"out";make_candidate(out,self.ref)
        path=out/"pca_scores.tsv"
        rows=path.read_text().splitlines();rows[1],rows[2]=rows[2],rows[1]
        path.write_text("\n".join(rows)+"\n")
        self.assertTrue(any("identifier" in e for e in exp.compare_folder(out,self.ref)))
        make_candidate(out,self.ref)
        Image.new("RGB",(240,180),"white").save(out/"pca.png")
        self.assertTrue(any("Blank" in e for e in exp.compare_folder(out,self.ref)))
        (out/"correlation_heatmap.png").write_bytes(b"not png")
        self.assertTrue(any(e.startswith("correlation_heatmap.png:") for e in exp.compare_folder(out,self.ref)))

    def test_input_rejection(self):
        plain=gzip.decompress(self.raw)
        cells=plain.splitlines()[1].split(b"\t");old=b"\t".join(cells)
        for wrong in (b"-1",b"1.5",b"",b"nan"):
            changed=plain.replace(old,b"\t".join(cells[:2]+[wrong]+cells[3:]),1)
            with self.subTest(wrong=wrong),self.assertRaises(ValueError):exp.read_reference(changed,False)
        zero=b"EntrezGeneID\tLength\tA\tB\tC\n1\t1\t0\t3\t2\n2\t1\t0\t2\t3\n"
        with self.assertRaisesRegex(ValueError,"Zero-size"):exp.read_reference(zero,False)

    def test_contract_fits_and_hides_reference_values(self):
        obj=exp.objective("counts.tsv.gz",self.ref)
        contract=agent.parse_output_contract(obj)
        self.assertEqual(contract["mode"],"single_script")
        self.assertEqual([f["name"] for f in contract["files"]],list(exp.OUTPUTS))
        self.assertLess(len(agent.task_text(obj)),1300)
        self.assertNotIn(format(float(self.ref.log_cpm[0,0]),".17g"),obj) if self.ref.log_cpm[0,0]!=0 else None

    def test_disposable_benchmark_integration_retry(self):
        prompts=[]
        def generate(prompt,raw_path):
            prompts.append(prompt)
            return {'action':'run','language':'python','code':'print("fixture")','reason':'test'}
        def docker(inputs,previous,script,out,log):
            self.assertEqual(script.stem,'agent_01')
            make_candidate(out,self.ref,bad=(len(prompts)==1))
            return 0,'ok'
        report=self.root/"report";report.mkdir()
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=20)
        with patch.object(ex,'preflight',return_value='sha256:test'),patch.object(ex,'generate',side_effect=generate),patch.object(ex,'docker_execute',side_effect=docker),patch.object(ex,'generate_plan') as planner:
            result=bench.run(args,report,"counts.tsv.gz",self.raw,self.genes,self.ref,exp)
            planner.assert_not_called()
        self.assertEqual(result["verdict"],"PASS",result.get("errors"))
        self.assertEqual([x["passed"] for x in result["independent_checks"]],[False,True])
        self.assertIn("Recompute log2",prompts[1])
        self.assertNotIn("max absolute error",prompts[1])
        self.assertTrue(all((report/"candidate"/name).is_file() for name in exp.OUTPUTS))
        self.assertEqual(len(prompts),2)

if __name__=="__main__":
    unittest.main()
