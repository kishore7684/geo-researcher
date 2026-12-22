"""Basic contract and artifact checks, not biological validation or a sandbox."""
import csv
import math
import re
from pathlib import Path

def resolve_obvious_paths(code, inventory):
    # Repair only precise placeholder paths where the exact basename is a staged input.
    for item in inventory:
        name=item['name']
        if '/' not in name and '\\' not in name:
            for quote in (chr(39), chr(34)):
                code=code.replace('/absolute/path/to/'+name+quote,'/inputs/'+name+quote)
    code=code.replace('/absolute/path/to/work/','/work/')
    return code

def validate_code(code,stage,language,count_contract=False):
    if '/absolute/path/' in code or '/path/to/' in code:
        raise ValueError('Unresolved placeholder path; use the concrete /inputs, /previous or /work paths.')
    if re.search(r'(?i)\b(?:pseudo[- ]?code|placeholder code|analysis code here|TODO:.*(?:analysis|implementation))\b',code):
        raise ValueError('Placeholder analysis code is not executable scientific work.')
    if re.search(r'(?i)\.to_csv\s*\([^\n]*[\'"][^\'"]*\.(?:png|jpg|jpeg|pdf)[\'"]',code):
        raise ValueError('Tables cannot be saved as image files.')
    if count_contract and stage=='analysis' and (language!='r' or not re.search(r'\bDESeq\s*\(',code)):
        raise ValueError('DESeq2 route requires an R script actually calling DESeq().')
    if count_contract and stage=='analysis':
        if '/previous/preprocess/counts.tsv' not in code:
            raise ValueError('Analysis must read /previous/preprocess/counts.tsv, not the original Excel workbook.')
        if '/inputs/sample_metadata.tsv' not in code:
            raise ValueError('Analysis must use reviewed /inputs/sample_metadata.tsv.')
    return code

def validate_output(folder,stage,count_contract=False):
    for p in folder.iterdir():
        if p.suffix.lower()=='.png':
            with p.open('rb') as f:
                if f.read(8)!=b'\x89PNG\r\n\x1a\n': raise ValueError('Not a real PNG: '+p.name)
    if not count_contract: return
    required={'preprocess':('counts.tsv','sample_identifiers.tsv','qc.json'),
              'analysis':('deseq2_results.tsv','methods.txt'),
              'report':('report.txt',)}[stage]
    for n in required:
        p=folder/n
        if not p.is_file() or p.stat().st_size==0: raise ValueError('Missing required artifact '+n)
    if stage=='analysis':
        with (folder/'deseq2_results.tsv').open(encoding='utf-8-sig',newline='') as f:
            r=csv.DictReader(f,delimiter='\t')
            expected={'gene_id','log2FoldChange','pvalue','padj'}
            if not expected.issubset(r.fieldnames or []): raise ValueError('DESeq2 result table missing required columns')
            count=0; genes=set(); finite=0
            for row in r:
                gene=row['gene_id']
                if not gene or gene in genes: raise ValueError('Blank or duplicate result gene identifier')
                genes.add(gene); count+=1
                for k in ('log2FoldChange','pvalue','padj'):
                    v=row[k]
                    if v in ('','NA','NaN'): continue
                    try: n=float(v)
                    except ValueError: raise ValueError('Invalid numeric result in '+k)
                    if not math.isfinite(n) or (k!='log2FoldChange' and not 0<=n<=1): raise ValueError('Invalid result range in '+k)
                    if k=='pvalue': finite+=1
            if not count or not finite: raise ValueError('No finite statistical results')
    if stage=='report' and not any(p.suffix.lower()=='.png' for p in folder.iterdir()):
        raise ValueError('Report must include at least one real PNG plot')
