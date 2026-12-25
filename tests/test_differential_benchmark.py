"""Offline QA checker tests; reference R execution is mocked only in tests."""
import csv
import gzip
import io
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from qa import differential_benchmark as de
import run_bioinformatics_benchmark as bench
from backend.services import agent_runtime, dynamic_executor as ex, workspace_objective

def mock_tables(out,ref,*,wrong=False,reverse=False):
    out=Path(out);out.mkdir(exist_ok=True)
    for name in de.OUTPUTS:
        n=len(ref.genes)
        p=np.linspace(.001,.9,n)
        arr=np.ones((n,len(de.FIELDS[name])-1))
        arr[:,-2]=p;arr[:,-1]=de.bh(p)
        arr[:,1 if name==de.OUTPUTS[0] else 0]=np.linspace(-4,4,n)
        # The fake reference exists only for test wiring.
        if wrong and name==de.OUTPUTS[0]:arr[0,1]*=-1
        rows=[(g,*row) for g,row in zip(ref.genes,arr)]
        (out/name).write_bytes(de.tab_bytes(de.FIELDS[name],reversed(rows) if reverse else rows))
    (out/"session_info.txt").write_text("mock session info")

class DifferentialTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.raw=de.fixture(42)
        self.n,self.ref=de.read_reference(self.raw,True,synthetic=True,name=de.SYNTHETIC_NAME)

    def test_fixture_and_contract(self):
        de.self_test()
        self.assertEqual(self.n,600)
        self.assertEqual(len(set(self.ref.units)),8)
        self.assertEqual(self.ref.groups,["control"]*4+["treatment"]*4)
        self.assertTrue(np.all(self.ref.counts.sum(axis=1)>=10))
        self.assertLess(len(self.ref.genes),self.n)
        obj=de.objective(de.SYNTHETIC_NAME,self.ref)
        self.assertLessEqual(len(agent_runtime.task_text(obj)),1300)
        self.assertEqual(agent_runtime.parse_output_contract(obj)["mode"],"single_script")
        self.assertTrue(workspace_objective.route(obj)["blocked"]) # never weaken public admission
        self.assertEqual(de.fixture(42),self.raw)
        self.assertNotEqual(de.fixture(123),self.raw)

    def test_real_mapping_not_column_order(self):
        # Reordered synthetic matrix with exact known real headers to test selection.
        cols=list(reversed(de.REAL_HEADERS))
        data=de.tab_bytes(["Length"]+cols+["EntrezGeneID"],
                          ([10,*[de.REAL_HEADERS.index(c)+10 for c in cols],str(g+1)] for g in range(100)))
        n,ref=de.read_reference(gzip.compress(data),True,synthetic=False,name=de.REAL_NAME)
        self.assertEqual(n,100)
        self.assertEqual(ref.samples,de.REAL_HEADERS[-4:])
        self.assertEqual(ref.groups,["pregnant","pregnant","lactating","lactating"])
        self.assertEqual(ref.counts[0].tolist(),[18,19,20,21])
        self.assertLessEqual(len(agent_runtime.task_text(de.objective(de.REAL_NAME,ref))),1300)
        with self.assertRaises(ValueError):de.read_reference(data,False,synthetic=False,name="unknown.tsv")
        with self.assertRaises(ValueError):de.read_reference(data.replace(de.REAL_HEADERS[0].encode(),b"unknown"),False,synthetic=False,name=de.REAL_NAME)

    def test_invalid_inputs(self):
        data=gzip.decompress(self.raw)
        rows=data.splitlines()
        for v in (b"-1",b"0.5",b"",b"2147483648",b"nan"):
            bad=rows[1].split(b"\t");bad[2]=v
            plain=b"\n".join([rows[0],b"\t".join(bad)]+rows[2:])
            with self.subTest(v=v),self.assertRaises(ValueError):
                de.read_reference(plain,False,synthetic=True,name=de.SYNTHETIC_NAME)
        with self.assertRaises(ValueError):
            de.read_reference(b"\n".join(rows+[rows[1]]),False,synthetic=True,name=de.SYNTHETIC_NAME)

    def test_comparison_alignment_and_wrong_values(self):
        out=self.root/"out";mock_tables(out,self.ref)
        for name in de.OUTPUTS:self.ref.tables[name]=de.read_table(out/name,self.ref.genes,de.FIELDS[name])
        mock_tables(out,self.ref,reverse=True)
        self.assertEqual(de.compare_folder(out,self.ref),[])
        mock_tables(out,self.ref,wrong=True)
        self.assertTrue(any("log2FoldChange" in e for e in de.compare_folder(out,self.ref)))
        mock_tables(out,self.ref)
        p=out/de.OUTPUTS[1];rows=p.read_text().splitlines()
        vals=rows[1].split("\t");vals[-1]="0";rows[1]="\t".join(vals)
        p.write_text("\n".join(rows)+"\n")
        self.assertTrue(any("FDR" in e for e in de.compare_folder(out,self.ref)))
        mock_tables(out,self.ref)
        p=out/de.OUTPUTS[0];rows=p.read_text().splitlines()
        vals=rows[1].split("\t");vals[1]="NA";rows[1]="\t".join(vals)
        p.write_text("\n".join(rows)+"\n")
        self.assertTrue(any("Undefined" in e for e in de.compare_folder(out,self.ref)))
        p.write_text("\n".join([rows[0],rows[2],*rows[2:]])+"\n")
        self.assertTrue(any("duplicate" in e for e in de.compare_folder(out,self.ref)))

    def test_no_api_call_when_oracle_fails(self):
        out=self.root/"report";out.mkdir()
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=10)
        with patch.object(ex,"preflight",return_value="sha256:test"),patch.object(ex,"docker_execute",return_value=(1,"R failed")),patch.object(ex,"generate") as gen:
            with self.assertRaisesRegex(ValueError,"Reference R failed"):
                bench.run(args,out,de.SYNTHETIC_NAME,self.raw,self.n,self.ref,de)
            gen.assert_not_called()

    def test_integration_retry_and_isolation(self):
        prompts=[];seen=[]
        def generate(prompt,raw_path):
            prompts.append(prompt)
            return {"action":"run","language":"r","code":"print('mock R')","reason":"test"}
        def docker(inputs,previous,script,out,log,image=None):
            seen.append(script.name)
            if script.name=="reference.R":
                self.assertTrue((inputs/"reference_counts.tsv").exists())
                self.assertEqual(image,"sha256:test")
                mock_tables(out,self.ref)
            else:
                self.assertEqual(set(p.name for p in Path(inputs).iterdir()),{de.SYNTHETIC_NAME,de.META})
                self.assertEqual((Path(inputs)/de.META).read_bytes(),de.metadata_bytes(self.ref))
                self.assertFalse((Path(previous)/de.OUTPUTS[0]).exists())
                self.assertEqual(script.name,"agent_01.R")
                mock_tables(out,self.ref,wrong=len(prompts)==1)
            return 0,"ok"
        report=self.root/"report";report.mkdir()
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=25)
        with patch.object(ex,"preflight",return_value="sha256:test"),patch.object(ex,"generate",side_effect=generate),patch.object(ex,"docker_execute",side_effect=docker),patch.object(ex,"generate_plan") as planner:
            result=bench.run(args,report,de.SYNTHETIC_NAME,self.raw,self.n,self.ref,de)
            planner.assert_not_called()
        self.assertEqual(result["verdict"],"PASS",result.get("errors"))
        self.assertEqual(seen,["reference.R","agent_01.R","agent_01.R"])
        self.assertEqual([c["passed"] for c in result["independent_checks"]],[False,True])
        self.assertIn("Independent reference rejected",prompts[1])
        self.assertNotIn("mismatch vs independent R reference",prompts[1])
        self.assertTrue(all((report/"candidate"/f).exists() for f in de.OUTPUTS))

if __name__=="__main__":unittest.main()
