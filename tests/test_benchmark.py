import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from backend.services import benchmark_math as bm, benchmark_jobs as jobs
from backend.routers import dynamic
from fastapi import HTTPException

def de(rows=20, offset=0., first=0, missing=False):
    return ('gene_id\tlog2FoldChange\tpadj\n'+''.join(
        f'g{i}\t{("NA" if missing and i==first else i/10+offset)}\t0.01\n' for i in range(first,first+rows))).encode()
def cl(labels):
    return ('cell_id\tcluster\n'+''.join(f'c{i}\t{x}\n' for i,x in enumerate(labels))).encode()
CFG=bm.config(.95,.99,.01,.001,.90)
class Bench(unittest.TestCase):
    def diff(self,a,b,cfg=CFG):
        fields=bm.SCHEMAS['deseq2']
        return bm.differential(bm.parse(a,fields),bm.parse(b,fields),'deseq2',cfg)[0]
    def test_identity_and_tolerance(self):
        self.assertEqual(self.diff(de(),de(offset=.005))['status'],'meets_reference_thresholds')
        self.assertEqual(self.diff(de(),de(offset=.1))['status'],'below_reference_thresholds')
    def test_coverage_missing_and_small(self):
        self.assertEqual(self.diff(de(),de(first=5))['status'],'below_reference_thresholds')
        self.assertFalse(self.diff(de(),de(missing=True))['checks']['missingness_agreement'])
        self.assertEqual(self.diff(de(5),de(5))['status'],'inconclusive')
    def test_input_validation(self):
        fields=bm.SCHEMAS['deseq2']
        for bad in (b'gene_id\tlog2FoldChange\tpadj\ng1\t1\t.01\ng1\t2\t.02\n',b'wrong\tpadj\n',b'gene_id\tlog2FoldChange\tpadj\n"unclosed'):
            with self.assertRaises(ValueError):bm.parse(bad,fields)
        with self.assertRaises(ValueError):self.diff(de(),de().replace(b'0.01',b'1.1'))
        with self.assertRaises(ValueError):self.diff(de(),de(offset=1e100))
        with self.assertRaises(ValueError):bm.config(float('nan'),.99,.01,.001,.9)
    def test_methylation_gzip(self):
        raw=b'probe_id\tdelta_beta\tp_adjusted\n'+b''.join(f'cg{i}\t0.2\t0.01\n'.encode() for i in range(20))
        fields=bm.SCHEMAS['methylation']
        r,_,_=bm.differential(bm.parse(gzip.compress(raw),fields,True),bm.parse(raw,fields),'methylation',CFG)
        self.assertEqual(r['status'],'meets_reference_thresholds')
    def test_clusters(self):
        fields=bm.SCHEMAS['clusters']
        a=bm.parse(cl(['0']*10+['1']*10),fields)
        b=bm.parse(cl(['cluster_candidate']*10+['B']*10),fields)
        r,_,c=bm.cluster_compare(a,b,CFG)
        self.assertAlmostEqual(r['metrics']['adjusted_rand_index'],1)
        self.assertEqual(r['status'],'meets_reference_thresholds')
        r,_,_=bm.cluster_compare(a,bm.parse(cl(['A','B']*10),fields),CFG)
        self.assertEqual(r['status'],'below_reference_thresholds')
        r,_,_=bm.cluster_compare(a,bm.parse(cl(['A']*20),fields),CFG)
        self.assertEqual(r['status'],'inconclusive')
    def test_saved_reference_and_route(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);p=root/'previous'/'analysis'/'deseq2_results.tsv';p.parent.mkdir(parents=True);p.write_bytes(de())
            req=dynamic.BenchmarkRequest(family='dynamic',run_id='a'*32,kind='deseq2',reference=de(offset=.005).decode(),source='synthetic independent fixture',context='same synthetic design',confirmed=True)
            with patch.object(jobs,'ROOT',root/'benchmarks'), patch.object(dynamic,'completed_run',return_value=(root,{})):
                r=dynamic.create_benchmark(req);bid=r['benchmark_id']
                self.assertEqual(r['status'],'meets_reference_thresholds')
                self.assertEqual(dynamic.get_benchmark(bid)['candidate_sha256'],jobs.hash_bytes(de()))
                self.assertEqual(gzip.decompress(jobs.product(bid,'reference.tsv.gz').read_bytes()),req.reference.encode())
                self.assertEqual(jobs.product(bid,'candidate.tsv').read_bytes(),de())
                self.assertIsNone(jobs.product(bid,'../state.json'))
                req.confirmed=False
                with self.assertRaises(HTTPException):dynamic.create_benchmark(req)
