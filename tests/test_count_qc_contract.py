import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from backend.services import count_qc_contract as qc
from backend.services import dynamic_executor as ex
from backend.services.dynamic_llm import SYSTEM, MAX_PROMPT_BYTES
from backend.services.execution_state import save, read_state
from test_dynamic_v2 import response

FILENAME='research-counts.txt.gz'
OBJECTIVE=qc.PREFIX+' '+json.dumps({'file':FILENAME,'gene_id':'EntrezGeneID','exclude':['Length']})
RAW='EntrezGeneID\tLength\tsample-A\tsample-B\tsample-C\n001\t1234\t0\t5\t9\n2\t999\t7\t0\t0\n3\t333\t3\t4\t0\n'
PREP='gene_id\tsample-A\tsample-B\tsample-C\n001\t0\t5\t9\n2\t7\t0\t0\n3\t3\t4\t0\n'
QC='sample_id\ttotal_library_size\tdetected_genes\tzero_count_percentage\nsample-A\t10\t2\t33.333333333\nsample-B\t9\t2\t33.333333333\nsample-C\t9\t1\t66.666666667\n'


class CountQCTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.inputs=self.root/'inputs';self.inputs.mkdir()
        self.out=self.root/'out';self.out.mkdir()
        self.put(RAW)
        self.spec=qc.parse(OBJECTIVE,[{'name':FILENAME}])

    def put(self,text):
        with gzip.open(self.inputs/FILENAME,'wt',encoding='utf-8',newline='') as f:f.write(text)

    def reference(self):return qc.reference(self.inputs,self.spec)
    def output(self,name,content): (self.out/name).write_text(content,encoding='utf-8')

    def test_reference_from_real_values_not_names_or_sample_orientation(self):
        ref=self.reference()
        self.assertEqual(ref['genes'],3)
        self.assertEqual(ref['samples'],['sample-A','sample-B','sample-C'])
        self.assertEqual(ref['totals'],[10,9,9])
        self.assertEqual(ref['detected'],[2,2,1])
        self.output('counts.tsv',PREP)
        self.assertIn('every selected count',qc.validate_stage('preprocess',self.out,ref))
        self.output('qc.tsv',QC)
        self.assertIn('match independent reference',qc.validate_stage('analysis',self.out,ref))

    def test_preprocess_rejects_lost_header_ids_values_and_annotation(self):
        ref=self.reference()
        bad=(PREP.split('\n',1)[1],PREP.replace('001\t','1\t'),PREP.replace('7\t0\t0','6\t0\t1'),
             RAW,PREP.replace('sample-A','renamed'),PREP.replace('3\t3\t4\t0\n',''))
        for table in bad:
            with self.subTest(table=table), self.assertRaises(ValueError):
                self.output('counts.tsv',table)
                qc.validate_stage('preprocess',self.out,ref)

    def test_analysis_rejects_row_axis_wrong_nonzero_count_and_inexact_total(self):
        ref=self.reference()
        bad=(QC.replace('sample-A','001'),QC.replace('10\t2','10\t3'),QC.replace('10\t2','11\t2'),
             QC.replace('33.333333333','0'),QC.replace('33.333333333','NaN'),QC+'extra\t1\t1\t0\n',
             QC.replace('sample-C\t9\t1\t66.666666667\n',''),QC.replace('sample_id','gene_id'))
        for table in bad:
            with self.subTest(table=table),self.assertRaises(ValueError):
                self.output('qc.tsv',table)
                qc.validate_stage('analysis',self.out,ref)

    def test_invalid_source_or_contract_blocked(self):
        for table in (RAW.replace('\t7\t','\t-7\t'),RAW.replace('\t7\t','\t7.5\t'),
                      RAW.replace('\t7\t','\tNA\t'),RAW.replace('3\t333','2\t333'),
                      RAW.replace('sample-A','sample-B'),RAW.replace('Length','Unknown'),
                      RAW+'bad\t1\n'):
            with self.subTest(table=table), self.assertRaises(ValueError):
                self.put(table);self.reference()
        from backend.services.workspace_objective import route
        self.assertEqual(route(OBJECTIVE.replace(FILENAME,'DESeq2-counts.txt.gz'))['kind'],'validated_count_qc')
        self.assertTrue(route('Perform DESeq2 differential expression')['blocked'])
        for invalid in ('{}','{"file":"../bad.tsv","gene_id":"g","exclude":[]}',
                        json.dumps({'file':FILENAME,'gene_id':'Length','exclude':['Length']})):
            with self.assertRaises(ValueError):qc.parse(qc.PREFIX+' '+invalid,[{'name':FILENAME}])

    def test_large_unsigned_counts_exact_and_limits_fail_closed(self):
        self.put('EntrezGeneID\tLength\tS\na\t10\t9007199254740993\nb\t20\t2\n')
        ref=self.reference()
        self.assertEqual(ref['totals'],[9007199254740995])
        with patch.object(qc,'MAX_ROWS',1),self.assertRaisesRegex(ValueError,'limit exceeded'):
            self.reference()
        with patch.object(qc,'MAX_TEXT',20),self.assertRaisesRegex(ValueError,'limit exceeded'):
            self.reference()

    def test_report_requires_both_files(self):
        ref=self.reference()
        self.output('report.txt','QC results')
        with self.assertRaisesRegex(ValueError,'qc.png'):qc.validate_stage('report',self.out,ref)
        # Stage contract validates delivery; general validate_output checks PNG signature.
        (self.out/'qc.png').write_bytes(b'preview')
        self.assertIn('human review',qc.validate_stage('report',self.out,ref))

    def test_worker_retries_bad_prep_and_bad_qc_before_handoff(self):
        run=self.root/'run';run.mkdir()
        state={'run_id':'test','accession':'','objective':OBJECTIVE,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        attempts={'preprocess':0,'analysis':0,'report':0}
        prompts=[]
        def generate(prompt,raw):
            stage=prompt.split(':',2)[1].strip()
            prompts.append(prompt);attempts[stage]+=1
            return response('print("fixture")')
        def execute(inputs,previous,script,out,log):
            stage=script.stem
            if stage=='preprocess':
                self.assertFalse((previous/'preprocess').exists())
                (out/'counts.tsv').write_text(PREP.split('\n',1)[1] if attempts[stage]==1 else PREP)
            elif stage=='analysis':
                self.assertEqual((previous/'preprocess'/'counts.tsv').read_text(),PREP)
                self.assertFalse((previous/'analysis').exists())
                (out/'qc.tsv').write_text(QC.replace('10\t2','10\t3') if attempts[stage]==1 else QC)
            else:
                self.assertEqual((previous/'analysis'/'qc.tsv').read_text(),QC)
                (out/'report.txt').write_text('Fixture report')
                (out/'qc.png').write_bytes(b'\x89PNG\r\n\x1a\nfixture')
            return 0,'ok'
        with patch.object(ex,'generate',side_effect=generate),patch.object(ex,'docker_execute',side_effect=execute),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{})
        result=read_state(run)
        self.assertEqual(result['status'],'executed_unvalidated',result.get('error'))
        self.assertEqual(result['count_qc_validation'],'passed')
        self.assertEqual(attempts,{'preprocess':2,'analysis':2,'report':1})
        self.assertEqual([s['status'] for s in result['steps']],['passed_execution','retryable_error','passed_execution','retryable_error','passed_execution','passed_execution'])
        self.assertEqual(len([s for s in result['steps'] if s.get('count_qc_check')]),3)
        self.assertIn('axis=0',prompts[2])
        self.assertIn('Independent QC calculation mismatch',prompts[3])
        self.assertTrue(all(len((SYSTEM+p).encode())<=MAX_PROMPT_BYTES for p in prompts))

    def test_worker_persistent_bad_preprocess_never_advances(self):
        run=self.root/'run';run.mkdir()
        state={'run_id':'test','accession':'','objective':OBJECTIVE,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        def execute(inputs,previous,script,out,log):
            self.assertEqual(script.stem,'preprocess')
            (out/'counts.tsv').write_text('broken\n1\n')
            return 0,'ok'
        with patch.object(ex,'generate',return_value=response('print("fixture")')),patch.object(ex,'docker_execute',side_effect=execute),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire();ex.worker(run,state,self.inputs,{},{})
        result=read_state(run)
        self.assertEqual(result['status'],'failed')
        self.assertEqual(result['count_qc_validation'],'not_completed')
        self.assertEqual(result['completed'],1)
        self.assertFalse((run/'previous'/'preprocess').exists())


if __name__=='__main__':unittest.main()
