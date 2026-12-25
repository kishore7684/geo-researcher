"""Offline tests; no paid model requests or network calls."""
import csv
import gzip
import io
import json
import math
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from qa import enrichment_benchmark as e
import run_bioinformatics_benchmark as bench
from backend.services import agent_runtime, dynamic_executor as ex, workspace_objective

def full_es(scores,genes,members):
    hit=set(members);weights=[abs(v) if g in hit else 0 for g,v in zip(genes,scores)]
    total=sum(weights);K=len(hit);N=len(genes)
    if not total:
        weights=[1 if g in hit else 0 for g in genes];total=K
    value=maximum=minimum=0.0
    for g,w in zip(genes,weights):
        value+=w/total if g in hit else -1/(N-K)
        maximum=max(value,maximum);minimum=min(value,minimum)
    return maximum if maximum>=-minimum-1e-12 else minimum

def write_candidate(out,ref,wrong=False):
    e.write_reference(out,ref)
    if wrong:
        p=Path(out)/"ranked_enrichment.tsv"
        rows=p.read_text().splitlines();parts=rows[1].split("\t");parts[2]=str(float(parts[2])+0.2)
        rows[1]="\t".join(parts);p.write_text("\n".join(rows)+"\n")

class EnrichmentTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup);self.root=Path(tmp.name)
        self.raw,self.sets,self.prov=e.fixture(42)
        self.ref=e.build_reference(self.raw,self.sets,42,self.prov)

    def test_math_reference(self):
        e.self_test()
        self.assertEqual(len(self.ref.genes),400)
        self.assertEqual(self.ref.tables["ora.tsv"]["GO_SIM_top"][:4],[400,45,25,25])
        self.assertTrue(self.ref.tables["ranked_enrichment.tsv"]["GO_SIM_top"][1]>0)
        self.assertTrue(self.ref.tables["ranked_enrichment.tsv"]["GO_SIM_bottom"][1]<0)
        # The oracle computes extrema at hit positions; compare full running sums.
        for k,members in self.sets.items():
            actual=full_es(self.ref.scores,self.ref.genes,members&set(self.ref.genes))
            self.assertAlmostEqual(self.ref.tables["ranked_enrichment.tsv"][k][1],actual,places=10)
            same=[]
            for draw in self.ref.nulls[k]:
                val=full_es(self.ref.scores,self.ref.genes,draw)
                if (val>=0)==(actual>=0):same.append(abs(val))
            row=self.ref.tables["ranked_enrichment.tsv"][k]
            self.assertEqual(row[-1],len(same))
            self.assertAlmostEqual(row[2],actual/(sum(same)/len(same)),places=10)
            self.assertEqual(row[3],(1+sum(v>=abs(actual)-1e-10 for v in same))/(1+len(same)))
        # Compare exact integer hypergeom against scipy's implementation if present.
        try:from scipy.stats import hypergeom
        except ImportError:return
        for N,M,K,k in [(400,45,25,25),(400,45,25,0),(27179,1500,150,20),(400,45,25,1)]:
            self.assertTrue(math.isclose(e.hypergeom_tail(N,M,K,k),hypergeom.sf(k-1,N,M,K),rel_tol=1e-10))

    def test_validator_wrong_values_and_ids(self):
        out=self.root/"candidate";write_candidate(out,self.ref)
        self.assertEqual(e.compare_folder(out,self.ref),[])
        for name,col in [("ora.tsv",4),("ora.tsv",5),("ora.tsv",6),("ranked_enrichment.tsv",2),
                         ("ranked_enrichment.tsv",3),("ranked_enrichment.tsv",4),("ranked_enrichment.tsv",5),
                         ("ranked_enrichment.tsv",6)]:
            p=out/name;old=p.read_text();rows=old.splitlines();row=rows[1].split("\t")
            row[col]=str(float(row[col])+0.2);rows[1]="\t".join(row);p.write_text("\n".join(rows)+"\n")
            self.assertTrue(e.compare_folder(out,self.ref),(name,col));p.write_text(old)
        p=out/"ora.tsv";rows=p.read_text().splitlines();p.write_text("\n".join(rows[:-1])+"\n")
        self.assertTrue(any("Missing terms" in a for a in e.compare_folder(out,self.ref)))

    def test_rank_and_draw_determinism(self):
        same=e.build_reference(self.raw,self.sets,42,self.prov)
        self.assertEqual(e.extra_inputs(self.ref),e.extra_inputs(same))
        other=e.build_reference(self.raw,self.sets,123,self.prov)
        self.assertNotEqual(self.ref.nulls,other.nulls)
        for k,draws in self.ref.nulls.items():
            self.assertEqual(len(draws),99)
            self.assertTrue(all(len(d)==len(set(d))==len(self.sets[k]&set(self.ref.genes)) for d in draws))
        rows=self.raw.splitlines()
        with self.assertRaises(ValueError):e.parse_ranks(b"\n".join(rows+[rows[-1]]))
        with self.assertRaises(ValueError):e.parse_ranks(b"\n".join([rows[0],rows[2],rows[1],*rows[3:]]))

    def test_real_inputs_go_gmt(self):
        # Small invented source files, not biological output; verify correct ID mapping.
        p=self.root/"de.tsv"
        p.write_bytes(e.tsv(["gene_id","stat","log2FoldChange","padj"],
                            ((str(i),i/10-10,1 if i>80 else -1,.001 if i>80 else .5) for i in range(1,151))))
        g=self.root/"gene2go.gz"
        header=["#tax_id","GeneID","GO_ID","Evidence","Qualifier","GO_term","PubMed","Category"]
        rows=[("10090",str(i),"GO:0000123","IDA","-","name","-","Process") for i in range(1,31)]
        rows.extend([("9606","50","GO:0000123","IDA","-","name","-","Process"),
                     ("10090","51","GO:0000123","IDA","NOT|involved_in","name","-","Process"),
                     ("10090","52","GO:0000123","IDA","-","name","-","Function")])
        g.write_bytes(gzip.compress(e.tsv(header,rows)))
        m=self.root/"licensed.gmt";m.write_text("KEGG_test\tdescription\t"+"\t".join(str(i) for i in range(50,90))+"\n")
        rank,sets,prov=e.real_inputs(p,g,[m],42)
        self.assertEqual(len(sets["GO:0000123"]),30)
        self.assertEqual(len(sets["KEGG_test"]),40)
        ref=e.build_reference(rank,sets,42,prov)
        self.assertEqual(len(ref.foreground),70)
        self.assertEqual(len(ref.genes),150)
        self.assertEqual(len(prov["collections"]),2)
        m.write_text("bad\tdescription\tTP53\n")
        with self.assertRaises(ValueError):e.real_inputs(p,g,[m],42)

    def test_latest_real_selection(self):
        reports=self.root/"qa";reports.mkdir()
        for n,s in [("biode_20260101","user-supplied real matrix"),("biode_20260102","synthetic"),("biode_20260103","user-supplied real matrix")]:
            f=reports/n;f.mkdir();(f/"candidate").mkdir()
            (f/"candidate"/"deseq2_results.tsv").write_text("fixture")
            (f/"result.json").write_text(json.dumps({"verdict":"FAIL_NUMERICAL" if n.endswith("03") else "PASS","benchmark":"differential","source":s,"control":"pregnant","treatment":"lactating","input_name":"GSE60450_Lactation-GenewiseCounts.txt.gz"}))
        self.assertEqual(e.latest_real_de(reports).parent.parent.name,"biode_20260101")

    def test_disposable_integration_retry(self):
        obj=e.objective(e.RANK_FILE,self.ref)
        self.assertLessEqual(len(agent_runtime.task_text(obj)),1300)
        self.assertEqual(workspace_objective.route(obj)["kind"],"agent")
        prompts=[]
        def generate(prompt,raw_path):
            prompts.append(prompt)
            return {"action":"run","language":"python","code":"print('mock')","reason":"test"}
        def docker(inputs,previous,script,out,log):
            self.assertEqual(set(p.name for p in inputs.iterdir()),{e.RANK_FILE,e.SETS,e.NULLS})
            self.assertEqual((inputs/e.SETS).read_bytes(),e.extra_inputs(self.ref)[e.SETS])
            self.assertFalse((inputs/e.OUTPUTS[0]).exists())
            # out is already created by worker; writer uses a temp dir for this test.
            mock=self.root/f"mock_{len(prompts)}";write_candidate(mock,self.ref,wrong=len(prompts)==1)
            for name in e.OUTPUTS:(out/name).write_bytes((mock/name).read_bytes())
            return 0,"ok"
        report=self.root/"report";report.mkdir()
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=25)
        with patch.object(ex,"preflight",return_value="sha256:test"),patch.object(ex,"generate",side_effect=generate),patch.object(ex,"docker_execute",side_effect=docker),patch.object(ex,"generate_plan") as planner:
            result=bench.run(args,report,e.RANK_FILE,self.raw,len(self.ref.genes),self.ref,e)
            planner.assert_not_called()
        self.assertEqual(result["verdict"],"PASS",result.get("errors"))
        self.assertEqual([x["passed"] for x in result["independent_checks"]],[False,True])
        self.assertIn("Independent enrichment QA rejected",prompts[1])
        self.assertNotIn("mismatch for GO_SIM",prompts[1])
        self.assertEqual(len(prompts),2)

if __name__=="__main__":unittest.main()
