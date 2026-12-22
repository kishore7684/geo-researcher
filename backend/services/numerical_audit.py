"""Numerical consistency, not scientific validation or independent re-fitting."""
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import spearmanr

REQUIRED = ['gene_id','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']
MAX_TABLE = 64*1024*1024

def read_result(path):
    if Path(path).stat().st_size > MAX_TABLE:
        raise ValueError('Result exceeds numerical audit size limit')
    d = pd.read_csv(path, sep='\t', dtype={'gene_id':str}, keep_default_na=False)
    if not set(REQUIRED).issubset(d.columns):
        raise ValueError('Missing DESeq2 fields')
    if d.empty or d.gene_id.str.strip().eq('').any() or d.gene_id.duplicated().any():
        raise ValueError('Empty or nonunique gene identifiers')
    for c in REQUIRED[1:]:
        d[c] = pd.to_numeric(d[c].replace({'NA':np.nan,'NaN':np.nan,'':np.nan}), errors='raise')
        if np.isinf(d[c]).any(): raise ValueError('Infinite statistic: '+c)
    return d

def bh(p):
    p=np.asarray(p,float)
    if not len(p): return p
    o=np.argsort(p); q=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    out=np.empty_like(q); out[o]=np.clip(q,0,1)
    return out

def audit(run, objective):
    from backend.services.verified_deseq2 import requested, contrast_for
    from backend.services.count_preparation import reviewed_design
    import json
    if not requested(objective):
        return {'status':'not_applicable','reason':'Exact numerical audit applies only to the explicit v2.3/v2.4 two-group DESeq2 workflow.'}
    pre=run/'previous'/'preprocess'; analysis=run/'previous'/'analysis'
    d=read_result(analysis/'deseq2_results.tsv')
    spec=json.loads((pre/'qc.json').read_text(encoding='utf-8'))['source']
    design, reason=reviewed_design(run/'inputs',spec)
    if reason: raise ValueError(reason)
    tr,co=contrast_for(objective,design)
    cols=[r['sample_id'] for r in design if r['condition'] in (tr,co)]
    if (pre/'counts.tsv').stat().st_size > MAX_TABLE: raise ValueError('Count table exceeds audit limit')
    counts=pd.read_csv(pre/'counts.tsv',sep='\t',dtype={'gene_id':str},keep_default_na=False)
    if counts.gene_id.duplicated().any() or counts.gene_id.str.strip().eq('').any(): raise ValueError('Invalid count IDs')
    x=counts[cols].to_numpy(dtype=float)
    if not (np.isfinite(x).all() and (x>=0).all() and (x==np.floor(x)).all()):
        raise ValueError('Invalid count matrix')
    expected=set(counts.loc[x.sum(axis=1)>=10,'gene_id'])
    p=d.pvalue.to_numpy(); q=d.padj.to_numpy(); l=d.log2FoldChange.to_numpy(); se=d.lfcSE.to_numpy(); z=d.stat.to_numpy()
    pv=np.isfinite(p); adj=np.isfinite(q); sig=adj & (q<.05)
    complete=np.isfinite(l)&np.isfinite(se)&np.isfinite(z)&(se>0)
    # DESeq2 all-zero-contrast convention: stat and LFC can both be zero.
    tests=[]
    def check(name,ok,detail=''):
        tests.append({'check':name,'passed':bool(ok),'detail':detail})
    check('Exact gene filter membership',set(d.gene_id)==expected,f'{len(d)} results; {len(expected)} expected')
    check('Numeric ranges',((p[pv]>=0)&(p[pv]<=1)).all() and ((q[adj]>=0)&(q[adj]<=1)).all() and (d.baseMean.dropna()>=0).all())
    check('Wald statistic = log2FC / SE',complete.any() and np.allclose(z[complete],l[complete]/se[complete],rtol=1e-7,atol=1e-8),f'{complete.sum()} finite positive-SE rows')
    zmask=pv & np.isfinite(z)
    # R and scipy differ around float underflow; compare both absolute and relative at ordinary values.
    calc=2*ndtr(-np.abs(z[zmask]))
    check('Two-sided Wald p-values',zmask.any() and np.allclose(p[zmask],calc,rtol=1e-6,atol=1e-300),f'{zmask.sum()} comparable rows')
    check('BH adjustment on independently retained rows',adj.any() and np.all(pv[adj]) and np.allclose(q[adj],bh(p[adj]),rtol=1e-6,atol=1e-300),f'{adj.sum()} finite adjusted p-values')
    check('Significant rows have finite effects',np.isfinite(l[sig]).all())
    # raw count correlations are QC, not evidence of independent replicates
    corr=pd.DataFrame(np.log2(x+1),columns=cols).corr()
    normalized=normalized_workbook_comparison(run,spec,design,tr,co,d)
    return {'status':'passed' if all(t['passed'] for t in tests) else 'failed',
            'normalized_workbook_comparison':normalized,
            'contrast':{'treatment':tr,'control':co},'checks':tests,
            'metrics':{'input_genes':len(counts),'result_genes':len(d),'finite_padj':int(adj.sum()),
                       'significant':int(sig.sum()),'up':int((sig&(l>0)).sum()),'down':int((sig&(l<0)).sum()),
                       'zero_pvalues':int((p==0).sum()),'selected_samples':len(cols)},
            'sample_ids':cols,'sample_correlation':[[float(v) if np.isfinite(v) else None for v in rr] for rr in corr.to_numpy()],
            'limitations':'Arithmetic checks only. Does not independently fit DESeq2, establish biological independence, batch effects, or reproduce published statistics.'}

def safe_audit(run, objective):
    try: return audit(run, objective)
    except (OSError,ValueError,KeyError,TypeError,OverflowError) as e:
        return {'status':'unavailable','reason':str(e)[:500]}

def normalized_workbook_comparison(run,spec,design,tr,co,result):
    """Optional exact raw->norm header mapping. Same data, not independent reproduction."""
    from openpyxl import load_workbook
    import zipfile
    from backend.services.dataset_inspector import regular
    filename=spec.get('file','')
    if not filename or Path(filename).name!=filename or not filename.lower().endswith('.xlsx'):
        return {'status':'not_available'}
    path=run/'inputs'/filename
    if not path.is_file() or not regular(path): return {'status':'not_available'}
    try:
        with zipfile.ZipFile(path) as z:
            if sum(i.file_size for i in z.infolist())>256*1024*1024: return {'status':'not_available'}
        book=load_workbook(path,read_only=True,data_only=True)
        try:
            sheet=book[spec['sheet']]
            h=int(spec['header'])
            if h<2 or h>20: return {'status':'not_available'}
            rows=sheet.values
            above=None
            for _ in range(h-1): above=next(rows)
            headers=list(next(rows))
            # A merged-style group heading must explicitly identify normalized columns.
            normalized=[]; heading=''
            for j,cell in enumerate(above):
                if cell is not None and str(cell).strip(): heading=str(cell).lower()
                if 'normalized' in heading or 'normalised' in heading: normalized.append(j)
            control=[r['sample_id'] for r in design if r['condition']==co]
            treatment=[r['sample_id'] for r in design if r['condition']==tr]
            ids=control+treatment
            if not all(x.endswith('_raw') for x in ids): return {'status':'not_available'}
            norm=[x[:-4]+'_norm' for x in ids]
            if any(headers.count(x)!=1 for x in norm+[spec['id']]): return {'status':'not_available'}
            cols=[headers.index(x) for x in norm]
            if not all(j in normalized for j in cols): return {'status':'not_available'}
            gid=headers.index(spec['id']); reference=[]
            for row in rows:
                vals=[row[j] for j in cols]
                if any(isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) or v<0 for v in vals):
                    return {'status':'not_available','reason':'Non-numeric normalized values'}
                c=float(np.mean(vals[:len(control)])); t=float(np.mean(vals[len(control):]))
                if c>0 and t>0: reference.append((str(row[gid]),math.log2(t/c)))
            ref=pd.DataFrame(reference,columns=['gene_id','log2fc'])
        finally: book.close()
        metrics,_=compare_reference(result,ref,'gene_id','log2fc')
        return {'status':'compared','metrics':metrics,
                'note':'Compared against ratios of workbook-provided normalized group means, excluding zero group means. Not an independent statistical reproduction.'}
    except (OSError, ValueError, KeyError, TypeError, IndexError, StopIteration, zipfile.BadZipFile) as e:
        return {'status':'not_available','reason':str(e)[:200]}

def compare_reference(result, reference, gene_col, effect_col, reverse=False):
    """Explicit same-contrast external fold-change reference; no guessed mappings."""
    if gene_col==effect_col: raise ValueError('Select different gene and fold-change columns.')
    ref=reference[[gene_col,effect_col]].copy()
    ref.columns=['gene_id','reference_log2fc']
    ref['gene_id']=ref.gene_id.astype(str)
    if ref.gene_id.str.strip().eq('').any() or ref.gene_id.duplicated().any():
        raise ValueError('Reference gene IDs must be nonempty and unique.')
    ref['reference_log2fc']=pd.to_numeric(ref.reference_log2fc,errors='raise')
    if reverse: ref['reference_log2fc']=-ref.reference_log2fc
    d=result[['gene_id','log2FoldChange']].merge(ref,on='gene_id',validate='one_to_one')
    d=d[np.isfinite(d.log2FoldChange)&np.isfinite(d.reference_log2fc)].copy()
    if len(d)<3: raise ValueError('Need at least 3 matched finite gene fold changes.')
    a=d.log2FoldChange.to_numpy(); b=d.reference_log2fc.to_numpy()
    pearson=float(np.corrcoef(a,b)[0,1]) if np.std(a)>0 and np.std(b)>0 else None
    spearman=float(spearmanr(a,b).statistic) if np.std(a)>0 and np.std(b)>0 else None
    d['difference']=a-b
    return {'matched':len(d),'result_genes':len(result),'reference_genes':len(ref),
            'pearson':pearson,'spearman':spearman,'direction_agreement':float(np.mean(np.sign(a)==np.sign(b))),
            'median_absolute_difference':float(np.median(np.abs(a-b)))},d
