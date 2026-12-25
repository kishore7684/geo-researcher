"""Offline GRN QA tests: no network, Docker or paid model calls."""
import gzip
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from qa import grn_benchmark as g
from backend.services import agent_runtime, dynamic_executor as ex, workspace_objective
from backend.services import dependency_manager as dep
import run_bioinformatics_benchmark as bench

def mock_edges(ref):
    # Artificial weights for testing checkers, not real algorithm output.
    return {(tf,target):(5.0 if ref.planted.get(target)==tf else .25)
            for target in ref.genes for tf in ref.tfs if tf!=target}

def candidate(out,ref,edges=None):
    if edges is None:edges=ref.edges
    ordered=sorted(edges.items(),key=lambda p:(-p[1],*p[0]))
    (out/g.OUTPUTS[0]).write_bytes(g.tsv(g.EDGE_HEADER,((tf,t,v) for (tf,t),v in ordered)))
    (out/g.OUTPUTS[1]).write_bytes(g.tsv(g.SUMMARY_HEADER,((tf,*v) for tf,v in g.summarize(edges,ref.tfs).items())))

class GRNTests(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory();self.addCleanup(t.cleanup);self.root=Path(t.name)
        self.raw,self.ref=g.fixture(42)
        self.ref.edges=mock_edges(self.ref)
    def test_fixture(self):
        g.self_test()
        self.assertEqual(g.recovery(self.ref.edges,self.ref.planted),1)
        self.assertEqual(len(gzip.decompress(self.raw).splitlines()),241)
        self.assertEqual(set(g.extra_inputs(self.ref)[g.TF_FILE].decode().splitlines()),set(self.ref.tfs))
        self.assertNotIn("planted",g.objective(g.NAME,self.ref))
    def test_bad_weights_and_edges(self):
        candidate(self.root,self.ref)
        self.assertEqual(g.compare_folder(self.root,self.ref),[])
        key=next(iter(self.ref.edges))
        for edited in (dict(self.ref.edges,**{}) | {key:99.0},
                       dict(self.ref.edges) | {(self.ref.tfs[0],self.ref.tfs[0]):5.0},
                       dict(self.ref.edges) | {("unknown",self.ref.genes[0]):1.0},
                       {k:v for k,v in self.ref.edges.items() if k!=key},
                       dict(self.ref.edges) | {key:float("nan")}):
            # A deliberately malformed/unknown TF cannot be summed by the writer.
            if any(tf not in self.ref.tfs for tf,_ in edited):
                candidate(self.root,self.ref)
                f=self.root/g.OUTPUTS[0];f.write_text(f.read_text()+"unknown\t"+self.ref.genes[0]+"\t1\n")
            else:candidate(self.root,self.ref,edited)
            self.assertTrue(g.compare_folder(self.root,self.ref))
    def test_summary_and_duplicate_rejection(self):
        candidate(self.root,self.ref)
        p=self.root/g.OUTPUTS[1]
        lines=p.read_text().splitlines();row=lines[1].split("\t");row[1]="0";lines[1]="\t".join(row)
        p.write_text("\n".join(lines)+"\n")
        self.assertIn("summary",g.compare_folder(self.root,self.ref)[0])
        candidate(self.root,self.ref)
        p=self.root/g.OUTPUTS[0];lines=p.read_text().splitlines()
        p.write_text("\n".join([lines[0],lines[1],*lines[1:]])+"\n")
        self.assertIn("Duplicate",g.compare_folder(self.root,self.ref)[0])
    def test_reject_wrong_sort(self):
        candidate(self.root,self.ref)
        p=self.root/g.OUTPUTS[0];lines=p.read_text().splitlines();lines[1],lines[-1]=lines[-1],lines[1]
        p.write_text("\n".join(lines)+"\n")
        self.assertIn("ordering",g.compare_folder(self.root,self.ref)[0])
    def test_real_input_preparation(self):
        cells=[f"cell{i}" for i in range(120)]
        genes=list(g.MOUSE_TFS[:6])+[f"other{i}" for i in range(90)]
        matrix=np.random.default_rng(1).uniform(0,5,(len(cells),len(genes)))
        matrix[:,0]=0 # Constant TF excluded.
        data=SimpleNamespace(genes=genes,cells=cells,norm=matrix)
        with patch.object(g.scqa,"real_subset",return_value=(b"mock",{"original_cells":1422})),patch.object(g.scqa,"read_reference",return_value=(len(genes),data)):
            raw,ref=g.real_inputs("mock",42)
            self.assertEqual(len(ref.tfs),5)
            self.assertEqual(len(ref.genes),69)
            self.assertNotIn(genes[0],ref.genes)
            self.assertEqual(gzip.decompress(raw).splitlines()[0].decode().split("\t")[1:],ref.genes)
            tf_file=self.root/"tfs.txt";tf_file.write_text("unknownA\nunknownB\nunknownC\n")
            with self.assertRaisesRegex(ValueError,"Fewer than 3"):
                g.real_inputs("mock",42,tf_file)
    def test_scoped_dependency_recipe(self):
        image=dep.dockerfile("geo-dynamic:0.1","sha256:mock",["grn"])
        self.assertIn("DASK_DATAFRAME__QUERY_PLANNING=False",image)
        for pin in ("arboreto==0.1.6","dask[complete]==2024.7.1","distributed==2024.7.1","numpy==1.26.4","pandas==2.2.3","scikit-learn==1.5.2","scipy==1.13.1"):
            self.assertIn(pin,image)
        other=dep.dockerfile("geo-dynamic:0.1","sha256:mock",["single_cell"])
        self.assertNotIn("DASK_DATAFRAME",other)
        self.assertNotIn("numpy==1.26.4",other)
    def test_preflight_before_llm(self):
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=25)
        with patch.object(ex,"preflight",side_effect=ex.InfrastructureError("mock")),patch.object(ex,"generate") as generate:
            with self.assertRaises(ex.InfrastructureError):
                bench.run(args,self.root,g.NAME,self.raw,len(self.ref.genes),self.ref,g)
            generate.assert_not_called()
    def test_mocked_run_with_repair(self):
        self.assertLessEqual(len(agent_runtime.task_text(g.objective(g.NAME,self.ref))),1300)
        self.assertEqual(workspace_objective.route(g.objective(g.NAME,self.ref))["kind"],"agent")
        prompts=[]
        def generate(prompt,raw_path):
            prompts.append(prompt)
            return {"action":"run","language":"python","code":"from arboreto.algo import grnboost2\nprint('mock')","reason":"test"}
        def ensure(manager,needed,notify=lambda *_:None):
            self.assertEqual(set(needed),{"grn"})
            manager.active=set(needed);manager.image="sha256:grn-mock";return manager.image
        def docker(inputs,previous,script,out,log,image=None):
            self.assertEqual(image,"sha256:grn-mock")
            self.assertEqual(set(p.name for p in inputs.iterdir()),{g.NAME,g.TF_FILE})
            self.assertEqual((inputs/g.NAME).read_bytes(),self.raw)
            edges=dict(self.ref.edges)
            if len(prompts)==1:edges[next(iter(edges))]+=1
            candidate(out,self.ref,edges)
            return 0,"ok"
        def reference(folder,ref,raw):
            folder.mkdir();ref.image_id="sha256:grn-mock";ref.truth_score=1
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=25)
        with patch.object(ex,"preflight",return_value="sha256:mock"),patch.object(ex,"generate",side_effect=generate),patch.object(ex,"docker_execute",side_effect=docker),patch.object(ex,"generate_plan") as planner,patch.object(dep.DependencyManager,"ensure",new=ensure),patch.object(g,"write_reference",side_effect=reference):
            result=bench.run(args,self.root,g.NAME,self.raw,len(self.ref.genes),self.ref,g)
            planner.assert_not_called()
        self.assertEqual(result["verdict"],"PASS",result.get("errors"))
        self.assertEqual([v["passed"] for v in result["independent_checks"]],[False,True])
        self.assertIn("Independent GRN QA rejected",prompts[1])
        self.assertNotIn("planted_mapping",prompts[1])
        self.assertEqual(len(prompts),2)
        self.assertEqual(set(p.name for p in (self.root/"candidate").iterdir()),set(g.OUTPUTS))

if __name__=="__main__":unittest.main()
