"""Offline tests for single-cell acceptance; Docker and LLM are mocked."""
import csv
import gzip
import io
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from PIL import Image
from qa import singlecell_benchmark as s
from backend.services import agent_runtime, workspace_objective, dynamic_executor as ex
from backend.services.dependency_manager import DependencyManager
import run_bioinformatics_benchmark as bench

def mock_snapshot(ref):
    hvg=np.zeros(len(ref.genes),dtype=bool);hvg[:s.HVG]=True
    x=ref.norm[:,hvg].astype(float);x-=x.mean(0)
    vals,vectors=np.linalg.eigh(x@x.T);vals=vals[::-1];vectors=vectors[:,::-1]
    pca=vectors[:,:s.PCS]*np.sqrt(vals[:s.PCS])
    n=len(ref.cells);g=np.zeros((n,n),dtype=np.float32)
    for i in range(n):g[i,(i+1)%n]=g[(i+1)%n,i]=1
    return dict(cells=np.asarray(ref.cells),genes=np.asarray(ref.genes),counts=ref.counts.copy(),
                norm=ref.norm.copy(),hvg=hvg,pca=pca,variance=vals[:s.PCS]/vals.sum(),graph=g,
                distances=g.copy(),labels=np.asarray([str(i//78) for i in range(n)]),
                umap=np.column_stack((np.sin(np.arange(n)/30),np.cos(np.arange(n)/30))))

def write_candidate(out,ref,bad=False):
    (out/"cell_qc.tsv").write_bytes(s.tsv_bytes(s.QC,ref.qc))
    (out/"processed.h5ad").write_bytes(b"wrong-mock" if bad else b"correct-mock")
    im=Image.new("RGB",(200,200),"white");im.putpixel((20,20),(0,0,0));im.save(out/"umap.png")

class SingleCellTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw,prov=s.fixture(42);cls.n,cls.ref=s.read_reference(cls.raw,True,prov)
        cls.snap=mock_snapshot(cls.ref)
    def setUp(self):
        t=tempfile.TemporaryDirectory();self.addCleanup(t.cleanup);self.root=Path(t.name)
        self.ref=self.__class__.ref
        self.ref.snapshot=self.snap
        self.ref.cached_digest="";self.ref.cached_snapshot={}
    def test_fixture_math_and_rejections(self):
        s.self_test()
        self.assertEqual((len(self.ref.cells),len(self.ref.genes)),(234,585))
        self.assertTrue(all(not g.startswith("ERCC-") for g in self.ref.genes))
        self.assertEqual(sum(row[-1] for row in self.ref.qc),234)
        self.assertTrue(all(row[-1]==0 for row in self.ref.qc[-6:]))
        rows=gzip.decompress(self.raw).splitlines()
        for bad in (b"\n".join([*rows,rows[-1]]),b"\n".join([rows[0],rows[1].replace(b'\t',b'\t-1',1),*rows[2:]])):
            with self.assertRaises(ValueError):s.read_reference(bad,False)
    def test_reference_geometry_and_permutations(self):
        s.compare_snapshots(self.snap,self.ref)
        candidate=dict(self.snap,pca=-self.snap["pca"],labels=np.asarray(["group"+v for v in self.snap["labels"]]),
                       umap=self.snap["umap"][:,::-1]+100)
        s.compare_snapshots(candidate,self.ref)
        for name,arr in [
            ("cells",self.snap["cells"][::-1]),
            ("counts",self.snap["counts"]+1),
            ("norm",self.snap["norm"]+1),
            ("hvg",np.roll(self.snap["hvg"],1)),
            ("pca",self.snap["pca"]*2),
            ("variance",self.snap["variance"]*2),
            ("graph",np.zeros_like(self.snap["graph"])),
            ("distances",self.snap["distances"]*2),
            ("labels",np.roll(self.snap["labels"],39)),
            ("umap",self.snap["umap"][np.random.default_rng(0).permutation(len(self.ref.cells))]),
        ]:
            with self.subTest(name=name),self.assertRaises(ValueError):
                s.compare_snapshots(dict(self.snap,**{name:arr}),self.ref)
    def test_qc_artifacts(self):
        write_candidate(self.root,self.ref)
        with patch.object(s,"inspect_h5ad",return_value=self.snap):
            self.assertEqual(s.compare_folder(self.root,self.ref),[])
            p=self.root/"cell_qc.tsv"
            rows=p.read_text().splitlines();parts=rows[1].split("\t");parts[2]="0";rows[1]="\t".join(parts)
            p.write_text("\n".join(rows)+"\n")
            self.assertTrue(any(v.startswith("cell_qc.tsv") for v in s.compare_folder(self.root,self.ref)))
            Image.new("RGB",(200,200),"white").save(self.root/"umap.png")
            self.assertTrue(any(v.startswith("umap.png") for v in s.compare_folder(self.root,self.ref)))
    def test_real_cell_subset_preserves_columns(self):
        p=self.root/s.REAL_NAME;cells=[f"cell-{i}" for i in range(1422)]
        header=["Gene\\Cell",*cells];data=[(f"g{i}",*range(1422)) for i in range(205)]
        p.write_bytes(gzip.compress(s.tsv_bytes(header,data)))
        raw,prov=s.real_subset(p,42)
        reader=csv.reader(io.StringIO(gzip.decompress(raw).decode()),delimiter="\t")
        h=next(reader);row=next(reader)
        self.assertEqual(len(h),321)
        self.assertEqual(h[1:],prov["selected_cells"])
        self.assertEqual(row[1:],[v.split("-")[1] for v in h[1:]])
        self.assertEqual(len(list(reader)),204)
        self.assertEqual(s.real_subset(p,42)[0],raw)
        self.assertNotEqual(s.real_subset(p,43)[0],raw)
    def test_preflight_no_paid_call(self):
        folder=self.root/"report";folder.mkdir()
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=25)
        with patch.object(ex,"preflight",side_effect=ex.InfrastructureError("test")),patch.object(ex,"generate") as llm:
            with self.assertRaises(ex.InfrastructureError):
                bench.run(args,folder,s.NAME,self.raw,self.n,self.ref,s)
            llm.assert_not_called()
    def test_mocked_disposable_pipeline_retries(self):
        obj=s.objective(s.NAME,self.ref)
        self.assertLessEqual(len(agent_runtime.task_text(obj)),1300)
        self.assertEqual(workspace_objective.route(obj)["kind"],"agent")
        prompts=[]
        def generate(prompt,raw_path):
            prompts.append(prompt)
            return {"action":"run","language":"python","code":"import scanpy as sc\nprint('mock')","reason":"test"}
        def ensure(dep,needed,notify=lambda *_:None):
            self.assertEqual(set(needed),{"single_cell"})
            dep.active=set(needed);dep.image="sha256:scanpy-test";return dep.image
        def docker(inputs,previous,script,out,log,image=None):
            self.assertEqual(image,"sha256:scanpy-test")
            self.assertEqual({p.name for p in inputs.iterdir()},{s.NAME})
            self.assertEqual((inputs/s.NAME).read_bytes(),self.raw)
            write_candidate(out,self.ref,bad=len(prompts)==1)
            return 0,"ok"
        def reference(folder,ref,raw):
            folder.mkdir();ref.reference_folder=folder;ref.image_id="sha256:scanpy-test";ref.snapshot=self.snap
        def inspect(path,ref):
            return dict(self.snap,norm=self.snap["norm"]+1) if path.read_bytes()==b"wrong-mock" else self.snap
        folder=self.root/"report";folder.mkdir()
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=30)
        with patch.object(ex,"preflight",return_value="sha256:base"),patch.object(ex,"generate",side_effect=generate),patch.object(ex,"docker_execute",side_effect=docker),patch.object(ex,"generate_plan") as planner,patch.object(DependencyManager,"ensure",new=ensure),patch.object(s,"write_reference",side_effect=reference),patch.object(s,"inspect_h5ad",side_effect=inspect):
            result=bench.run(args,folder,s.NAME,self.raw,self.n,self.ref,s)
            planner.assert_not_called()
        self.assertEqual(result["verdict"],"PASS",result.get("errors"))
        self.assertEqual([c["passed"] for c in result["independent_checks"]],[False,True])
        self.assertIn("Independent single-cell QA rejected",prompts[1])
        self.assertEqual(len(prompts),2)
        self.assertEqual(set(p.name for p in (folder/"candidate").iterdir()),set(s.OUTPUTS))

if __name__=="__main__":unittest.main()
