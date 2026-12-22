import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import csv
from backend.services.geo_acquisition import series_url, Links, parse_matrix_header, safe_name, download
from backend.services.input_review import inspect, save_review, staged_selection, exact_matches
from backend.services.data_explorer import explore_directory
from backend.services.count_preparation import preparation_code, explicit_count_table

class AcquisitionTests(unittest.TestCase):
    def test_urls_and_names(self):
        self.assertEqual(series_url('GSE99884','suppl'),'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99884/suppl/')
        self.assertIn('/GSEnnn/GSE12/',series_url('GSE12','matrix'))
        for s in ('../../test','https://example.com/x','x\\y','CON.txt'):
            with self.assertRaises(ValueError): safe_name(s)
        with self.assertRaises(ValueError): series_url('GSE1/..','suppl')
        p=Links(); p.feed('<a href="GSE1_counts.xlsx">a</a><a href="../">x</a><a href="GSE1_RAW.tar.gz">b</a>')
        self.assertEqual(p.names,['GSE1_counts.xlsx'])
    def test_sample_header(self):
        lines=[b'!Sample_title\t"sample A"\t"sample B"\n',b'!Sample_geo_accession\t"GSM1"\t"GSM2"\n',
               b'!Sample_characteristics_ch1\t"treatment: A"\t"treatment: B"\n',b'!series_matrix_table_begin\n',
               b'whatever\n']
        s=parse_matrix_header(lines)
        self.assertEqual(s[1]['gsm'],'GSM2')
        self.assertEqual(s[0]['characteristics'],['treatment: A'])
        self.assertEqual(exact_matches(['GSM1','GSM2_raw'],s)[1]['match'],'manual review')
    def test_sample_header_inconsistent(self):
        with self.assertRaises(ValueError): parse_matrix_header([b'!Sample_geo_accession\tGSM1\tGSM2\n',b'!Sample_title\tA\n'])
    def test_download_no_overwrite(self):
        class Resp:
            def __enter__(self): return self
            def __exit__(self,*args): pass
            def read(self,n):
                if getattr(self,'done',False): return b''
                self.done=True; return b'gene\ta\n'
        with tempfile.TemporaryDirectory() as tmp,patch('backend.services.geo_acquisition.fetch',return_value=Resp()):
            r=download(Path(tmp),'GSE12','suppl','counts.tsv')
            self.assertEqual((Path(r['directory'])/'counts.tsv').read_bytes(),b'gene\ta\n')
            with self.assertRaises(ValueError): download(Path(tmp),'GSE12','suppl','counts.tsv')
            with self.assertRaises(ValueError): download(Path(tmp),'GSE12','suppl','counts.tar.gz')

class ReviewTests(unittest.TestCase):
    def fixture(self,root):
        root.joinpath('sample_counts.tsv').write_text('gene_id\tGSM1\tGSM2\tGSM3\tGSM4\n0001\t2\t3\t4\t5\ng2\t0\t2\t3\t4\n')
        selection={'file':'sample_counts.tsv','sheet':'table','id':'gene_id','columns':['GSM1','GSM2','GSM3','GSM4'],'raw_counts_reviewed':True}
        rows=[{'sample_id':f'GSM{i}','condition':'A' if i<3 else 'B','biological_unit':f'u{i}'} for i in range(1,5)]
        return selection,rows
    def test_review_and_actual_flat_extraction(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); selection,rows=self.fixture(root)
            self.assertEqual(inspect(root)['tables'][0]['integer_columns'],selection['columns'])
            r=save_review(root,selection,rows,True,evidence_note='Fixture raw counts and independent units')
            spec=staged_selection(root,explore_directory(root))
            self.assertEqual(spec,r['count_spec'])
            out=root/'out'; out.mkdir()
            code=preparation_code(spec).replace("Path('/inputs')",f"Path({str(root)!r})").replace("Path('/work')",f"Path({str(out)!r})")
            exec(compile(code,'<trusted>','exec'),{})
            with (out/'counts.tsv').open(newline='') as f: self.assertEqual(list(csv.reader(f,delimiter='\t'))[1],['0001','2','3','4','5'])
            with self.assertRaises(ValueError):save_review(root,selection,rows,True,evidence_note='Fixture')
            (root/'sample_metadata.tsv').write_text('changed')
            with self.assertRaisesRegex(ValueError,'metadata changed'):staged_selection(root,explore_directory(root))
    def test_changed_count_input_blocks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); selection,rows=self.fixture(root)
            save_review(root,selection,rows,True,evidence_note='Fixture')
            p=root/'sample_counts.tsv';p.write_text(p.read_text().replace('2\t3\t4\t5','3\t3\t4\t5'))
            with self.assertRaisesRegex(ValueError,'input changed'):staged_selection(root,explore_directory(root))
    def test_requires_review_and_unique_units(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); selection,rows=self.fixture(root)
            with self.assertRaises(ValueError): save_review(root,selection,rows,False,evidence_note='Fixture')
            rows[1]['biological_unit']=rows[0]['biological_unit']
            with self.assertRaises(ValueError): save_review(root,selection,rows,True,evidence_note='Fixture')
    def test_fractional_counts_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); selection,rows=self.fixture(root)
            p=root/'sample_counts.tsv';p.write_text(p.read_text().replace('2\t3\t4\t5','2.5\t3\t4\t5'))
            with self.assertRaises(ValueError): explicit_count_table(explore_directory(root),selection)
