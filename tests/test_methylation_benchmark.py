"""Offline checks of reference arithmetic, strict input checks, and queue wiring."""
import gzip
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from qa import methylation_data as md
from qa import methylation_benchmark as m
from qa import methylation_classifier_benchmark as c
from qa.differential_benchmark import bh
from backend.services import dynamic_executor as ex,agent_runtime,workspace_objective
import run_bioinformatics_benchmark as bench

def dmp_candidate(folder,ref,bad=False):
    genes,x=md.dmp_matrix(ref)
    p=np.array([1e-8 if g in ref.planted else .4 for g in genes])
    arr=np.column_stack([x,np.ones(len(genes)),p,bh(p)])
    if bad:arr[0,2]+=.01
    (folder/m.OUTPUTS[0]).write_bytes(md.tsv(m.FIELDS[m.OUTPUTS[0]],zip(ref.samples,*md.qc(ref).T)))
    (folder/m.OUTPUTS[1]).write_bytes(md.tsv(m.FIELDS[m.OUTPUTS[1]],zip(genes,*arr.T)))

def clf_candidate(folder,ref,bad=False):
    (folder/c.OUTPUTS[0]).write_bytes(md.tsv(c.FIELDS[0],md.train_features(ref)))
    (folder/c.OUTPUTS[1]).write_bytes(md.tsv(c.FIELDS[1],
        ((ref.samples[i],ref.groups[i],(.7 if bad else .8) if ref.groups[i]=="case" else .2)
        for i in ref.holdout)))

class MethylationTests(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory();self.addCleanup(t.cleanup);self.root=Path(t.name)
    def test_self_tests(self):
        m.self_test();c.self_test()
    def test_bad_beta(self):
        for v in ('-0.01','1.1','Inf','-Inf','garbage'):
            with self.assertRaises(ValueError):md.beta_value(v)
        self.assertTrue(np.isnan(md.beta_value("NA")))
        self.assertEqual(md.beta_value("0"),0)
    def test_sample_status_not_title(self):
        path=self.root/md.REAL_NAME
        with gzip.open(path,"wt") as f:
            f.write('!Series_geo_accession\tGSE32393\n!Sample_geo_accession\tGSM801706\n!Sample_title\tcancer\n!series_matrix_table_begin\n')
        with self.assertRaisesRegex(ValueError,"explicit status"):md.source_matrix(path)
    def test_geo_metadata_alignment(self):
        path=self.root/md.REAL_NAME
        ids=[f"GSM{i}" for i in range(801706,801843)]
        status=["status(0=healthy,1=cancer): "+str(int(i>=23)) for i in range(137)]
        with gzip.open(path,"wb") as f:
            f.write(md.tsv(["!Series_geo_accession","GSE32393"],[
                ["!Sample_geo_accession",*ids],["!Sample_characteristics_ch1",*status],
                ["!Sample_characteristics_ch1",*[f"dataid: {i}" for i in range(137)]],
                ["!series_matrix_table_begin"],["ID_REF",*ids[::-1]]]))
            # 137 samples, a 27k-style beta matrix in reversed sample column order
            suffix=("\t"+"\t".join(["0.75"]*114+["0.25"]*23)+"\n").encode()
            for i in range(26000):f.write(str("cg%08d"%i).encode()+suffix)
            f.write(b"!series_matrix_table_end\n")
        raw,ref=md.real_inputs(path,42)
        self.assertEqual(ref.samples,ids);self.assertEqual(ref.groups[:23],["control"]*23)
        self.assertEqual(ref.beta.shape,(1024,137));self.assertTrue(np.all(ref.beta[:,:23]==.25))
        self.assertTrue(np.all(ref.beta[:,23:]==.75));self.assertTrue(ref.provenance["unique_dataids_checked"])
    def test_limma_validation(self):
        _,ref=m.fixture(42);dmp_candidate(self.root,ref);ref.tables=m.read_outputs(self.root,ref)
        self.assertEqual(m.compare_folder(self.root,ref),[])
        dmp_candidate(self.root,ref,True);self.assertTrue(m.compare_folder(self.root,ref))
        dmp_candidate(self.root,ref)
        path=self.root/m.OUTPUTS[1]
        lines=path.read_text().splitlines();r=lines[1].split("\t");r[-1]="0.9";lines[1]="\t".join(r)
        path.write_text("\n".join(lines)+"\n")
        self.assertIn("BH",m.compare_folder(self.root,ref)[0])
    def test_classifier_validation_and_private_truth(self):
        _,ref=c.fixture(42);clf_candidate(self.root,ref);ref.tables,ref.metrics=c.read_outputs(self.root,ref)
        self.assertEqual(c.compare_folder(self.root,ref),[]);self.assertEqual(ref.metrics["balanced_accuracy"],1)
        extra=c.extra_inputs(ref)
        self.assertEqual(set(extra),{"train_labels.tsv","holdout_samples.tsv"})
        train=extra["train_labels.tsv"].decode()
        self.assertTrue(all(ref.samples[i] not in train for i in ref.holdout))
        self.assertNotIn("sample_id_mapping",c.objective(c.NAME,ref))
        clf_candidate(self.root,ref,True)
        self.assertIn("random forest",c.compare_folder(self.root,ref)[0])
        clf_candidate(self.root,ref)
        p=self.root/c.OUTPUTS[0];lines=p.read_text().splitlines();lines[1],lines[2]=lines[2],lines[1]
        p.write_text("\n".join(lines)+"\n")
        self.assertIn("rank",c.compare_folder(self.root,ref)[0])
    def exercise(self,case,language,write):
        raw,ref=case.fixture(42)
        obj=case.objective(case.NAME,ref)
        self.assertLessEqual(len(agent_runtime.task_text(obj)),1300)
        self.assertEqual(workspace_objective.route(obj)["kind"],"agent")
        prompts=[]
        def generate(prompt,raw_path):
            prompts.append(prompt)
            return {"action":"run","language":language,"code":"print('mock')","reason":"test"}
        def reference(folder,r,data):
            folder.mkdir();r.image_id="sha256:mock"
            write(folder,r)
            if case is c:r.tables,r.metrics=c.read_outputs(folder,r)
            else:r.tables=m.read_outputs(folder,r)
        def docker(inputs,previous,script,out,log,image=None):
            self.assertEqual(set(p.name for p in inputs.iterdir()),{case.NAME,*case.extra_inputs(ref)})
            self.assertEqual((inputs/case.NAME).read_bytes(),raw)
            write(out,ref,bad=len(prompts)==1)
            return 0,"ok"
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=25)
        with patch.object(ex,"preflight",return_value="sha256:mock"),patch.object(ex,"generate",side_effect=generate),patch.object(ex,"docker_execute",side_effect=docker),patch.object(ex,"generate_plan") as planner,patch.object(case,"write_reference",side_effect=reference):
            result=bench.run(args,self.root,case.NAME,raw,len(ref.genes),ref,case)
            planner.assert_not_called()
        self.assertEqual(result["verdict"],"PASS",result.get("errors"))
        self.assertEqual([v["passed"] for v in result["independent_checks"]],[False,True])
        self.assertIn("Independent methylation",prompts[1])
        self.assertNotIn("sample_id_mapping",prompts[1])
        self.assertEqual(set(p.name for p in (self.root/"candidate").iterdir()),set(case.OUTPUTS))
        if case is c:self.assertEqual(result["heldout_metrics"]["balanced_accuracy"],1)
    def test_dmp_queue_repair(self):self.exercise(m,"r",dmp_candidate)
    def test_classifier_queue_repair(self):self.exercise(c,"python",clf_candidate)

if __name__=="__main__":unittest.main()
