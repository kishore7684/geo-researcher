import csv
import json
import tempfile
import unittest
from pathlib import Path
from openpyxl import Workbook
from backend.services.data_explorer import explore_directory
from backend.services.count_preparation import choose_count_table, preparation_code, reviewed_design
from backend.services.stage_validation import resolve_obvious_paths, validate_code, validate_output

class CountPreparationTests(unittest.TestCase):
    def test_actual_extraction_logic(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); inp=root/'inputs'; out=root/'work'; inp.mkdir(); out.mkdir()
            w=Workbook(); s=w.active
            s.append([None,'RAW COUNTS',None,'normalized'])
            s.append(['feature.IDs','one_raw','two_raw','one_norm'])
            s.append(['g1',3,7,0.25]); s.append(['g2',0,2,0.1])
            w.save(inp/'arbitrary.xlsx')
            spec=choose_count_table(explore_directory(inp),'DESeq2')
            self.assertEqual(spec['columns'],['one_raw','two_raw'])
            # Execute only the trusted template, using temp dirs instead of Docker mounts.
            code=preparation_code(spec).replace("Path('/inputs')",f"Path({str(inp)!r})").replace("Path('/work')",f"Path({str(out)!r})")
            exec(compile(code,'<trusted_template>','exec'),{})
            validate_output(out,'preprocess',True)
            with (out/'counts.tsv').open(newline='') as f:
                self.assertEqual(list(csv.reader(f,delimiter='\t')),[['gene_id','one_raw','two_raw'],['g1','3','7'],['g2','0','2']])
            self.assertFalse(json.loads((out/'qc.json').read_text())['design_verified'])
            self.assertIsNone(reviewed_design(inp,spec)[0])
    def test_metadata_gate(self):
        with tempfile.TemporaryDirectory() as d:
            inp=Path(d); spec={'columns':['a','b','c','d']}
            p=inp/'sample_metadata.tsv'
            p.write_text('sample_id\tcondition\tbiological_unit\na\tA\tu1\nb\tA\tu2\nc\tB\tu3\nd\tB\tu4\n')
            self.assertIsNone(reviewed_design(inp,spec)[1])
            p.write_text(p.read_text().replace('u4','u3'))
            self.assertIsNone(reviewed_design(inp,spec)[0])
    def test_path_repair(self):
        code=resolve_obvious_paths("pd.read_excel('/absolute/path/to/input.xlsx')",[{'name':'input.xlsx'}])
        self.assertIn('/inputs/input.xlsx',code)
        with self.assertRaises(ValueError): validate_code("open('/absolute/path/to/missing.xlsx')",'preprocess','python')
    def test_placeholder_and_fake_png(self):
        with self.assertRaises(ValueError): validate_code("# DESeq2 analysis code here",'analysis','r',True)
        with self.assertRaises(ValueError): validate_code("df.to_csv('fake.png')",'report','python')
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); (p/'fake.png').write_text('not an image')
            with self.assertRaises(ValueError): validate_output(p,'report')
    def test_analysis_contract(self):
        with self.assertRaises(ValueError): validate_code('print("done")','analysis','r',True)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); (p/'deseq2_results.tsv').write_text('gene_id\tlog2FoldChange\tpvalue\tpadj\ng\t1\t0.01\t0.02\n')
            (p/'methods.txt').write_text('test')
            validate_output(p,'analysis',True)
            (p/'deseq2_results.tsv').write_text('gene_id\tlog2FoldChange\tpvalue\tpadj\ng\t1\t4\t0.02\n')
            with self.assertRaises(ValueError): validate_output(p,'analysis',True)
