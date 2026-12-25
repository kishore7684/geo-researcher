"""Offline tests for independent ATAC/ChIP acceptance and dynamic retries."""
import gzip
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace

from backend.services import agent_runtime,dynamic_executor as ex,workspace_objective
from qa import peak_benchmark as p
import run_bioinformatics_benchmark as bench

def candidate(folder,ref,bad=False):
    summary=list(ref.expected[p.OUTPUTS[0]][0])
    if bad:summary[6]+=1
    (folder/p.OUTPUTS[0]).write_bytes(p.tsv(p.SUMMARY,[summary]))
    (folder/p.OUTPUTS[1]).write_bytes(p.tsv(p.ANNOT,ref.expected[p.OUTPUTS[1]]))

class PeakTests(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory();self.addCleanup(t.cleanup);self.root=Path(t.name)

    def test_independent_self_tests(self):
        for task in ("atac","chip"):
            c=p.Case(task)
            c.self_test()
            self.assertEqual(c.fixture(42)[0],c.fixture(42)[0])
            self.assertNotEqual(c.fixture(42)[0],c.fixture(43)[0])

    def test_touching_nested_and_duplicate(self):
        a=[("chr1",0,10),("chr1",0,10),("chr1",3,7),("chr2",0,3)]
        b=[("chr1",10,20),("chr1",5,15),("chr2",3,4)]
        self.assertEqual(p.coverage(a,b),(13,16,5,24))
        self.assertEqual([p.hits(x,p.boundaries(b)) for x in a],[1,1,1,0])
        self.assertEqual([p.hits(x,p.boundaries(a)) for x in b],[0,3,0])

    def test_gtf_and_tie(self):
        plus=["chr1","x","gene","101","400",".","+",".",'gene_id "gZ";']
        minus=["chr1","x","gene","1","121",".","-",".",'gene_id "gA";']
        self.assertEqual(p.parse_gene(plus),("chr1",100,"gZ"))
        self.assertEqual(p.parse_gene(minus),("chr1",120,"gA"))
        gi=p.gene_index([p.parse_gene(plus),p.parse_gene(minus)])
        self.assertEqual(p.nearest(("chr1",100,120),gi),("gA",10,1))
        self.assertEqual(p.nearest(("chr1",2119,2121),gi),("gA",2000,1))
        self.assertEqual(p.nearest(("chr1",2120,2122),gi),("gA",2001,0))
        self.assertEqual(p.nearest(("chr2",0,1),gi),("NA","NA",0))
        same=p.gene_index([("chr1",100,"gB"),("chr1",100,"gA")])
        self.assertEqual(p.nearest(("chr1",100,101),same),("gA",0,1))

    def test_real_input_preparation(self):
        a,b,g=p.fixture_rows(42,10)
        a[0][:3]=["chr22","100","200"];b[0][:3]=["chr22","150","250"]
        g[0][:5]=["chr22","QA","gene","1","100"]
        paths=[self.root/"A.narrowPeak.gz",self.root/"B.narrowPeak.gz",self.root/"G.gtf.gz"]
        for path,rows in zip(paths,(a,b,g)):
            with gzip.open(path,"wt",encoding="utf-8") as f:
                f.write("# test header\n")
                for row in rows:f.write("\t".join(row)+"\n")
        c=p.Case("atac")
        raw,ref=c.real_inputs(*paths,"GRCh38")
        self.assertEqual(ref.a,[("chr22",100,200)])
        self.assertEqual(ref.b,[("chr22",150,250)])
        self.assertEqual(ref.expected[p.OUTPUTS[0]][0][4:8],(100,100,50,150))
        self.assertEqual(len(ref.genes),1)
        self.assertEqual(len(raw.splitlines()),1)
        self.assertEqual(ref.provenance["original_peak_counts"],[len(a),len(b)])
        self.assertEqual(len(ref.provenance["source_files"][0]["sha256"]),64)
        with self.assertRaisesRegex(ValueError,"GRCh38"):c.real_inputs(*paths,"hg19")
        with self.assertRaisesRegex(ValueError,"distinct"):c.real_inputs(paths[0],paths[0],paths[2],"GRCh38")

    def test_bad_input(self):
        row=["chr22","0","5","peak","1",".","2","3","4","1"]
        for edited in (row[:-1],row[:1]+["-1"]+row[2:],row[:1]+["5"]+row[2:],row[:1]+["0.5"]+row[2:]):
            with self.assertRaises(ValueError):p.parse_peak(edited,10)
        with self.assertRaises(ValueError):p.parse_gene(["chr22","foo","gene","1","5",".",".",".",'gene_id "a";'])

    def test_wrong_outputs(self):
        c=p.Case("chip");_,r=c.fixture(42)
        candidate(self.root,r);self.assertEqual(c.compare_folder(self.root,r),[])
        candidate(self.root,r,True)
        self.assertIn("shared_bp",c.compare_folder(self.root,r)[0])
        candidate(self.root,r)
        f=self.root/p.OUTPUTS[1]
        lines=f.read_text().splitlines();row=lines[1].split("\t");row[5]="invented";lines[1]="\t".join(row)
        f.write_text("\n".join(lines)+"\n")
        self.assertIn("nearest gene",c.compare_folder(self.root,r)[0])
        candidate(self.root,r);lines=f.read_text().splitlines();lines[2]=lines[1]
        f.write_text("\n".join(lines)+"\n")
        self.assertIn("duplicate",c.compare_folder(self.root,r)[0])

    def exercise(self,task):
        c=p.Case(task);raw,r=c.fixture(42);obj=c.objective(c.NAME,r)
        self.assertLessEqual(len(agent_runtime.task_text(obj)),1300)
        self.assertEqual(workspace_objective.route(obj)["kind"],"agent")
        prompts=[]
        def generate(prompt,raw_path):
            prompts.append(prompt)
            return {"action":"run","language":"python","code":"print('mock script')","reason":"test"}
        def docker(inputs,previous,script,out,log,image=None):
            self.assertEqual(set(f.name for f in inputs.iterdir()),{c.NAME,c.B,p.GENES})
            self.assertEqual((inputs/c.NAME).read_bytes(),raw)
            self.assertEqual((inputs/c.B).read_bytes(),r.b_bytes)
            candidate(out,r,bad=len(prompts)==1)
            return 0,"ok"
        args=SimpleNamespace(resource="standard",synthetic=True,timeout=25)
        with patch.object(ex,"preflight",return_value="sha256:mock"),patch.object(ex,"generate",side_effect=generate),patch.object(ex,"docker_execute",side_effect=docker),patch.object(ex,"generate_plan") as planner:
            res=bench.run(args,self.root,c.NAME,raw,len(r.genes),r,c)
            planner.assert_not_called()
        self.assertEqual(res["verdict"],"PASS",res.get("errors"))
        self.assertEqual([v["passed"] for v in res["independent_checks"]],[False,True])
        self.assertIn("Independent peak geometry",prompts[1])
        self.assertNotIn("reference/peak_overlap.tsv",prompts[1])
        self.assertEqual(res["peaks_a"],len(r.a))
        self.assertEqual(set(f.name for f in (self.root/"candidate").iterdir()),set(p.OUTPUTS))
    def test_atac_queue_repair(self):self.exercise("atac")
    def test_chip_queue_repair(self):self.exercise("chip")

if __name__=="__main__":unittest.main()
