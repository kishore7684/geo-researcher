"""Independent-reference agreement metrics, not biological or clinical validation."""
import csv
import gzip
import io
import math
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

MAX_REFERENCE=32*1024*1024
MAX_ROWS=900000
MAX_DECODED=128*1024*1024
SCHEMAS={'deseq2':('gene_id','log2FoldChange','padj'),
         'methylation':('probe_id','delta_beta','p_adjusted'),
         'clusters':('cell_id','cluster')}

def parse(raw,fields,compressed=False):
    try:return _parse(raw,fields,compressed)
    except (csv.Error,EOFError,UnicodeError) as exc:raise ValueError("Invalid TSV encoding or structure") from exc

def _parse(raw,fields,compressed=False):
    raw=bytes(raw)
    if compressed:
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as f:raw=f.read(MAX_DECODED+1)
    if not 0<len(raw)<=MAX_DECODED:raise ValueError('Table exceeds decoded size limit')
    reader=csv.reader(io.StringIO(raw.decode('utf-8-sig')),delimiter='\t',strict=True)
    header=next(reader,[])
    if len(header)>128 or len(header)!=len(set(header)) or not set(fields).issubset(header):raise ValueError('Need unique header fields: '+', '.join(fields))
    ix=[header.index(x) for x in fields];rows=[];seen=set()
    for row in reader:
        if len(row)!=len(header) or len(rows)>=MAX_ROWS:raise ValueError('Malformed or oversized table')
        values=[row[i] for i in ix];key=values[0]
        if not key or key!=key.strip() or len(key)>512 or any(ord(c)<32 for c in key) or key in seen:raise ValueError('Blank, duplicate or malformed exact identifier')
        seen.add(key);rows.append(values)
    if not rows:raise ValueError('Reference/result table has no rows')
    return pd.DataFrame(rows,columns=fields)

def numeric(series,name,prob=False):
    s=series.replace({'NA':np.nan,'NaN':np.nan,'':np.nan})
    x=pd.to_numeric(s,errors='raise').to_numpy(dtype=float)
    if np.isinf(x).any() or (prob and ((x[np.isfinite(x)]<0)|(x[np.isfinite(x)]>1)).any()):raise ValueError('Invalid '+name)
    return x

def config(coverage,agreement,effect_atol,fdr_atol,ari_threshold):
    vals=(coverage,agreement,effect_atol,fdr_atol,ari_threshold)
    if not all(math.isfinite(v) for v in vals) or not .5<=coverage<=1 or not .5<=agreement<=1 or not 0<=effect_atol<=10 or not 0<=fdr_atol<=1 or not 0<=ari_threshold<=1:
        raise ValueError('Invalid benchmark tolerances')
    return dict(min_coverage=coverage,min_agreement=agreement,effect_atol=effect_atol,fdr_atol=fdr_atol,min_ari=ari_threshold,minimum_comparable=10)

def coverage(a,b,key):
    aa=set(a[key]);bb=set(b[key]);matched=len(aa&bb)
    return {'candidate_rows':len(aa),'reference_rows':len(bb),'matched_rows':matched,'candidate_coverage':matched/len(aa),'reference_coverage':matched/len(bb)}

def choose_status(checks,n):
    return 'inconclusive' if n<10 else 'meets_reference_thresholds' if all(checks.values()) else 'below_reference_thresholds'

def correlation(a,b,rank=False):
    if len(a)<2 or np.ptp(a)==0 or np.ptp(b)==0:return None
    v=float(spearmanr(a,b).statistic if rank else np.corrcoef(a,b)[0,1])
    return v if math.isfinite(v) else None

def differential(a,b,kind,cfg):
    key,eff,fdr=SCHEMAS[kind]
    for t in (a,b):
        t[eff]=numeric(t[eff],eff);t[fdr]=numeric(t[fdr],fdr,True)
        if (np.abs(t[eff].dropna())>1e6).any():raise ValueError('Effect magnitude exceeds supported range')
        if kind=='methylation' and (np.abs(t[eff].dropna())>1+1e-9).any():raise ValueError('Delta beta must be within [-1,1]')
    metrics=coverage(a,b,key)
    j=a.merge(b,on=key,how='outer',suffixes=('_candidate','_reference'),indicator=True,validate='one_to_one')
    common=j['_merge'].eq('both').to_numpy()
    x=j[eff+'_candidate'].to_numpy(float);y=j[eff+'_reference'].to_numpy(float)
    q=j[fdr+'_candidate'].to_numpy(float);r=j[fdr+'_reference'].to_numpy(float)
    both=common&np.isfinite(x)&np.isfinite(y)&np.isfinite(q)&np.isfinite(r)
    ef=common&np.isfinite(x)&np.isfinite(y);qf=common&np.isfinite(q)&np.isfinite(r)
    missing_mismatch=common&((np.isfinite(x)!=np.isfinite(y))|(np.isfinite(q)!=np.isfinite(r)))
    effect_ok=ef&(np.abs(x-y)<=cfg['effect_atol']+1e-12);fdr_ok=qf&(np.abs(q-r)<=cfg['fdr_atol']+1e-12)
    n=int(both.sum());agree=int((both&effect_ok&fdr_ok).sum())
    threshold=1.0 if kind=='deseq2' else .1
    ac=both&(q<.05)&(np.abs(x)>=threshold);bc=both&(r<.05)&(np.abs(y)>=threshold)
    union=int((ac|bc).sum());inter=int((ac&bc).sum())
    sign=both&(np.abs(x)>=threshold)&(np.abs(y)>=threshold)
    metrics.update(comparable_rows=n,effect_comparable_rows=int(ef.sum()),fdr_comparable_rows=int(qf.sum()),
       missingness_mismatches=int(missing_mismatch.sum()),joint_agreement_rows=agree,
       joint_agreement_fraction=agree/n if n else None,
       comparable_fraction_of_matched=n/metrics['matched_rows'] if metrics['matched_rows'] else 0.,
       effect_mae=float(np.mean(np.abs(x[ef]-y[ef]))) if ef.any() else None,
       effect_rmse=float(np.sqrt(np.mean((x[ef]-y[ef])**2))) if ef.any() else None,
       effect_pearson=correlation(x[ef],y[ef]),effect_spearman=correlation(x[ef],y[ef],True),
       fdr_mae=float(np.mean(np.abs(q[qf]-r[qf]))) if qf.any() else None,
       selected_candidate=int(ac.sum()),selected_reference=int(bc.sum()),selected_overlap=inter,
       selected_jaccard=inter/union if union else None,sign_comparable_rows=int(sign.sum()),
       sign_agreement=float(np.mean(np.sign(x[sign])==np.sign(y[sign]))) if sign.any() else None,
       selection_rule=f'FDR < 0.05 and absolute effect >= {threshold:g}; matched finite rows only')
    checks={'candidate_id_coverage':metrics['candidate_coverage']>=cfg['min_coverage'],
            'reference_id_coverage':metrics['reference_coverage']>=cfg['min_coverage'],
            'finite_comparable_coverage':metrics['comparable_fraction_of_matched']>=cfg['min_coverage'],
            'missingness_agreement':not bool(missing_mismatch.any()),
            'joint_effect_fdr_agreement':n>0 and agree/n>=cfg['min_agreement']}
    j['effect_absolute_error']=np.where(ef,np.abs(x-y),np.nan);j['fdr_absolute_error']=np.where(qf,np.abs(q-r),np.nan)
    j['within_both_tolerances']=np.where(both,np.where(effect_ok&fdr_ok,'yes','no'),'not_comparable')
    return {'status':choose_status(checks,n),'metrics':metrics,'checks':checks},j,None

def comb2(v):return v*(v-1)//2

def cluster_compare(a,b,cfg, candidate_label='cluster'):
    for t,col in ((a,candidate_label),(b,'cluster')):
        if t[col].str.strip().eq('').any() or t[col].nunique()>200:raise ValueError('Missing or >200 distinct cluster labels')
    a=a.rename(columns={candidate_label:'cluster'})
    metrics=coverage(a,b,'cell_id');j=a.merge(b,on='cell_id',how='outer',suffixes=('_candidate','_reference'),indicator=True,validate='one_to_one')
    q=j[j['_merge']=='both'];n=len(q)
    c=pd.crosstab(q.cluster_candidate,q.cluster_reference)
    nc,nr=c.shape
    ari=None
    if n>=2 and nc>=2 and nr>=2 and nc<n and nr<n:
        cells=sum(comb2(int(v)) for v in c.to_numpy().ravel())
        sa=sum(comb2(int(v)) for v in c.sum(axis=1));sb=sum(comb2(int(v)) for v in c.sum(axis=0))
        expectation=sa*sb/comb2(n);denom=(sa+sb)/2-expectation
        ari=float((cells-expectation)/denom) if denom else None
    metrics.update(comparable_rows=n,candidate_clusters=nc,reference_clusters=nr,adjusted_rand_index=ari,
                   note='ARI compares partitions independently of arbitrary cluster names; no cell-type accuracy implied.')
    checks={'candidate_id_coverage':metrics['candidate_coverage']>=cfg['min_coverage'],'reference_id_coverage':metrics['reference_coverage']>=cfg['min_coverage'],
            'adjusted_rand_index':ari is not None and ari>=cfg['min_ari']}
    status='inconclusive' if ari is None else choose_status(checks,n)
    c.columns=['reference:'+str(v) for v in c.columns];c.index.name='candidate_cluster'
    return {'status':status,'metrics':metrics,'checks':checks},j,c.reset_index()
