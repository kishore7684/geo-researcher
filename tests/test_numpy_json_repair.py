import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from backend.services import dynamic_executor as ex
from backend.services.dynamic_llm import build_prompt, SYSTEM, MAX_PROMPT_BYTES
from backend.services.execution_state import save, read_state
from backend.services.stage_handoff import repair_numpy_json_scalars
from test_dynamic_v2 import response
from test_stage_handoff import OBJECTIVE

try:
    import numpy as np
    import pandas as pd
except ImportError:
    np=pd=None


class NumpyJSONRepairTests(unittest.TestCase):
    @unittest.skipIf(np is None,'Optional host NumPy/pandas; installed in execution image')
    def test_actual_scalar_and_pandas_sum(self):
        script="""import json
import pandas as pd
import numpy as np
from io import StringIO
df = pd.read_csv(StringIO('value\\n17\\n31\\n-2\\n'))
sum_value = df['value'].sum()
payload = {'sum': sum_value, 'nested': [np.float32(1.25), np.bool_(True), np.uint64(2**63+9)]}
encoded = json.dumps(payload)
out = StringIO()
json.dump(payload, out)
"""
        with self.assertRaisesRegex(TypeError,'int64 is not JSON serializable'):exec(script,{})
        repaired,n=repair_numpy_json_scalars(script)
        self.assertEqual(n,2)
        ns={};exec(repaired,ns)
        expected={'sum':46,'nested':[1.25,True,2**63+9]}
        actual=json.loads(ns['encoded'])
        self.assertEqual(actual,expected)
        self.assertEqual(json.loads(ns['out'].getvalue()),expected)
        self.assertIs(type(actual['sum']),int)
        self.assertIs(type(actual['nested'][1]),bool)
        self.assertEqual(repair_numpy_json_scalars(repaired),(repaired,0))

    @unittest.skipIf(np is None,'Optional host NumPy/pandas')
    def test_unsupported_types_still_fail(self):
        script='import json\nencoded=json.dumps(value)'
        repaired,n=repair_numpy_json_scalars(script)
        self.assertEqual(n,1)
        for value in (np.array([1,2]), np.complex64(1+2j), object()):
            with self.subTest(value=repr(value)), self.assertRaises(TypeError):exec(repaired,{'value':value})
        if isinstance(np.longdouble(1).item(),np.longdouble):
            with self.assertRaises(TypeError):exec(repaired,{'value':np.longdouble(1)})

    def test_explicit_encoder_and_ambiguous_imports_unchanged(self):
        for script in (
            'import json\njson.dumps(value, default=str)',
            'import json\njson.dumps(value, cls=MyEncoder)',
            'import json\njson.dumps(value, **options)',
            'import json\njson.dumps(*args)',
            'import json\njson=other\njson.dumps(value)',
            'import json\ndef f(json):\n    return json.dumps(value)',
            'import json\njson.dumps=other\njson.dumps(value)',
            'import json\nsetattr(json,"dumps",other)\njson.dumps(value)',
            'import json\nfrom other import *\njson.dumps(value)',
            'from other import json\njson.dumps(value)',
            'import json\nimport other as json\njson.dumps(value)',
            'import json\nfrom other import json\njson.dumps(value)',
            'import json\n_geo_encode_numpy_scalar=0\njson.dumps(value)',
            'print("no serializer")'):
            with self.subTest(script=script):self.assertEqual(repair_numpy_json_scalars(script),(script,0))

    def test_preserve_comments_future_unicode_and_trailing_comma(self):
        script='#!/usr/bin/env python\n# coding: utf-8\n"""description"""\nfrom __future__ import annotations\nimport json as j\n# keep comment\nencoded=j.dumps({"μ": (5)}, # data\n ensure_ascii=False,\n)\n'
        repaired,n=repair_numpy_json_scalars(script)
        self.assertEqual(n,1)
        for line in ('#!/usr/bin/env python','# coding: utf-8','"""description"""','from __future__ import annotations','# keep comment','# data','ensure_ascii=False,'):
            self.assertIn(line,repaired)
        ns={};exec(repaired,ns)
        self.assertEqual(ns['encoded'],'{"μ": 5}')
        self.assertEqual(ns['__doc__'],'description')

    def test_explicit_stage_emphasis_preserves_objective(self):
        for stage,wanted in [('preprocess','read /inputs/numbers.csv and save the table as /work/prepared.csv.'),
                             ('analysis','read /previous/preprocess/prepared.csv and compute the sum'),
                             ('report','read /previous/analysis/sum.json and save /work/report.txt')]:
            prompt=build_prompt(stage+': generic instruction',OBJECTIVE,{},[],[],'')
            self.assertIn('CURRENT stage deliverable ONLY: '+wanted,prompt)
            self.assertIn('Objective: '+OBJECTIVE,prompt)
            self.assertLessEqual(len((SYSTEM+prompt).encode()),MAX_PROMPT_BYTES)
        prompt=build_prompt('preprocess','Ordinary custom research objective',{},[],[],'')
        self.assertNotIn('CURRENT stage deliverable ONLY',prompt)

    @unittest.skipIf(np is None,'Optional host NumPy/pandas')
    def test_worker_records_repair_and_runs_computation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);src=root/'inputs';src.mkdir()
            raw='label,value\na,17\nb,31\nc,-2\n'
            (src/'numbers.csv').write_text(raw)
            run=root/'run';run.mkdir()
            state={'run_id':'test','accession':'','objective':OBJECTIVE,'status':'queued','completed':0,'total':4,'steps':[]}
            save(run,state)
            scripts={
                'preprocess':'import pandas as pd\ndf=pd.read_csv("/inputs/numbers.csv")\ndf.to_csv("/work/prepared.csv",index=False)',
                'analysis':'import pandas as pd\ndf=pd.read_csv("/previous/preprocess/prepared.csv")\nwith open("/work/sum.json","w") as f:\n    json.dump({"sum":df["value"].sum()}, f)',
                'report':'import json\nfrom pathlib import Path\nresult=json.loads(Path("/previous/analysis/sum.json").read_text())\nPath("/work/report.txt").write_text(str(result["sum"]))'}
            def generate(prompt,raw_path):
                stage=prompt.split(':',2)[1].strip()
                return response(scripts[stage])
            def execute(inputs,previous,script,out,log):
                # Run only these test-owned static fixture scripts on the host,
                # never live model output. Production execution stays in Docker.
                code=script.read_text().replace('/previous/',previous.as_posix()+'/').replace('/inputs/',inputs.as_posix()+'/').replace('/work/',out.as_posix()+'/')
                exec(compile(code,'<trusted test fixture>','exec'),{})
                return 0,'ok'
            with patch.object(ex,'generate',side_effect=generate), patch.object(ex,'docker_execute',side_effect=execute),patch.object(ex,'preflight',return_value='sha256:test'):
                ex.LOCK.acquire();ex.worker(run,state,src,{},{})
            result=read_state(run)
            self.assertEqual(result['status'],'executed_unvalidated',result.get('error'))
            self.assertEqual((run/'previous'/'preprocess'/'prepared.csv').read_text(),raw)
            self.assertEqual(json.loads((run/'previous'/'analysis'/'sum.json').read_text()),{'sum':46})
            self.assertEqual((run/'previous'/'report'/'report.txt').read_text(),'46')
            analysis=next(s for s in result['steps'] if s['stage']=='analysis')
            self.assertEqual(analysis['generator'],'llm')
            self.assertIn('Inserted missing standard-library import: json',analysis['code_repairs'])
            self.assertTrue(any('numeric-only NumPy scalar' in r for r in analysis['code_repairs']))

if __name__=='__main__':unittest.main()
