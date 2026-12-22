import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from backend.services import dynamic_executor as ex
from backend.services.dynamic_llm import build_prompt, MAX_PROMPT_BYTES, SYSTEM
from backend.services.execution_state import save, read_state
from backend.services.stage_handoff import (artifact_schema, repair_missing_stdlib_imports,
    passthrough_spec, validate_passthrough, runtime_refusal, contradicted_column_absence)
from test_dynamic_v2 import response

OBJECTIVE=('Synthetic arithmetic test only. Preprocess: read /inputs/numbers.csv and save the table as /work/prepared.csv. '
           'Analysis: read /previous/preprocess/prepared.csv and compute the sum of the value column; save /work/sum.json with one numeric sum field. '
           'Report: read /previous/analysis/sum.json and save /work/report.txt containing the sum. Use actual data, not guessed values.')

class HandoffTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.src=self.root/'inputs';self.src.mkdir()
        self.raw='label,value\na,13\nb,19\n'
        (self.src/'numbers.csv').write_text(self.raw,encoding='utf-8')
        self.out=self.root/'out';self.out.mkdir()

    def test_csv_and_json_schema_observed(self):
        p=self.src/'numbers.csv'
        self.assertEqual(artifact_schema(p)['header'],['label','value'])
        q=self.out/'sum.json';q.write_text('{"sum":32}',encoding='utf-8')
        self.assertEqual(artifact_schema(q)['keys'],['sum'])
        prior=[{'stage':'analysis','artifacts':ex.artifacts(self.out)}]
        prompt=build_prompt('report: report from results','summarize',{},[],prior,'')
        self.assertIn('/previous/analysis/sum.json',prompt)
        self.assertIn('"keys":["sum"]',prompt)
        self.assertLessEqual(len(prompt.encode())+len(SYSTEM.encode()),MAX_PROMPT_BYTES)

    def test_wide_and_malformed_schema_bounded(self):
        p=self.out/'wide.tsv';p.write_text('\t'.join('g'+str(i) for i in range(1000))+'\n1\n',encoding='utf-8')
        info=artifact_schema(p)
        self.assertEqual(info['header_count'],1000)
        self.assertTrue(info['header_truncated'])
        self.assertEqual(len(info['header']),24)
        q=self.out/'invalid.json';q.write_text('{broken',encoding='utf-8')
        self.assertIn('note',artifact_schema(q))
        p.write_text('x'*70000,encoding='utf-8')
        self.assertIn('note',artifact_schema(p))

    def test_missing_json_import_repaired(self):
        code='"""doc"""\nfrom __future__ import annotations\nresult=json.dumps({"sum":32})\n'
        patched,names=repair_missing_stdlib_imports(code)
        self.assertEqual(names,['json'])
        self.assertIn('from __future__ import annotations\nimport json\n',patched)
        env={};exec(patched,env)
        self.assertEqual(json.loads(env['result']),{'sum':32})

    def test_existing_and_shadowed_names_not_modified(self):
        for code in ('import json\njson.dumps(1)','json = object()\njson.x',
                     'def f(json):\n    return json.x','from thing import *\njson.x',
                     'import other as json\njson.x','unknown.x'):
            with self.subTest(code=code):self.assertEqual(repair_missing_stdlib_imports(code),(code,[]))

    def test_explicit_passthrough_rejects_changed_header_and_values(self):
        self.assertEqual(passthrough_spec(OBJECTIVE),('numbers.csv','prepared.csv'))
        target=self.out/'prepared.csv'
        target.write_text('label,renamed\na,13\nb,19\n')
        with self.assertRaisesRegex(ValueError,'preserve column names'):validate_passthrough(OBJECTIVE,self.src,self.out)
        target.write_text('label,value\na,99\nb,19\n')
        with self.assertRaisesRegex(ValueError,'changed data'):validate_passthrough(OBJECTIVE,self.src,self.out)
        target.write_text('label,value\na,13\nb,19\n')
        validate_passthrough(OBJECTIVE,self.src,self.out)
        # Other scientific transformations are not forced to be copies.
        target.write_text('label,normalized\na,0.1\nb,0.9\n')
        validate_passthrough('Normalize input counts and output prepared.csv',self.src,self.out)

    def test_runtime_block_guard(self):
        self.assertTrue(runtime_refusal("KeyError: 'value'", "Script exit 1: KeyError: 'value'"))
        self.assertFalse(runtime_refusal("KeyError: 'value'; missing biological replicates","Script exit 1: KeyError: 'value'"))
        self.assertFalse(runtime_refusal("KeyError: 'value'","Missing evidence"))
        self.assertFalse(runtime_refusal("Missing raw counts","Script exit 1: KeyError: 'value'"))

    def test_column_refusal_only_if_unambiguously_present(self):
        attrs=ex.artifacts(self.src)
        previous=[{'stage':'preprocess','artifacts':attrs}]
        self.assertTrue(contradicted_column_absence("KeyError: 'value'",previous))
        self.assertFalse(contradicted_column_absence("KeyError: 'unknown'",previous))
        self.assertFalse(contradicted_column_absence("KeyError: 'value'; missing biological replicates",previous))
        (self.src/'other.csv').write_text('other,key\na,1\n')
        self.assertFalse(contradicted_column_absence("KeyError: 'value'",[{'stage':'preprocess','artifacts':ex.artifacts(self.src)}]))

    def test_integrated_handoff_repair_and_retry(self):
        run=self.root/'run';run.mkdir()
        state={'run_id':'test','accession':'','objective':OBJECTIVE,'status':'queued','completed':0,'total':4,'steps':[]}
        save(run,state)
        prompts=[];pre=0;ana=0;executions=[]
        def generate(prompt,raw):
            nonlocal pre,ana
            prompts.append(prompt)
            if prompt.startswith('CURRENT stage: preprocess:'):
                pre+=1;return response('print("prepare")')
            if prompt.startswith('CURRENT stage: analysis:'):
                ana+=1
                if ana==2:return {'action':'block','language':'python','code':'','reason':"KeyError: 'value' encountered"}
                return response('with open("/work/sum.json","w") as f:\n    json.dump({"sum": 13+19}, f)')
            return response('print("report")')
        def runner(inputs,prev,script,out,log):
            stage=script.stem;executions.append(stage)
            if stage=='preprocess':
                (out/'prepared.csv').write_text('label,wrong\na,13\nb,19\n' if pre==1 else self.raw)
            elif stage=='analysis':
                self.assertIn('import json',script.read_text())
                self.assertEqual((prev/'preprocess'/'prepared.csv').read_text(),self.raw)
                if ana==1:return 1,"Traceback: KeyError: 'value'"
                (out/'sum.json').write_text('{"sum":32}')
            else:(out/'report.txt').write_text('32')
            return 0,'ok'
        with patch.object(ex,'generate',side_effect=generate),patch.object(ex,'docker_execute',side_effect=runner),patch.object(ex,'preflight',return_value='sha256:test'):
            ex.LOCK.acquire()
            ex.worker(run,state,self.src,{},{})
        result=read_state(run)
        self.assertEqual(result['status'],'executed_unvalidated',result.get('error'))
        self.assertEqual(executions,['preprocess','preprocess','analysis','analysis','report'])
        self.assertTrue(any('preserve column names' in p for p in prompts))
        first_ana=next(p for p in prompts if p.startswith('CURRENT stage: analysis:'))
        self.assertIn('"header":["label","value"]',first_ana)
        self.assertTrue(any('not established scientific infeasibility' in p for p in prompts))
        self.assertTrue(any(s.get('code_repairs') for s in result['steps']))
        self.assertTrue(any('"keys":["sum"]' in p for p in prompts if p.startswith('CURRENT stage: report:')))
        self.assertEqual(json.loads((run/'previous'/'analysis'/'sum.json').read_text())['sum'],32)
