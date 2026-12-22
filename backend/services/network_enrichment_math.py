"""Exact-ID reference parsing and local ORA; shared trusted host/container code."""
import math
import re
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

def parse_tf(text):
    lines=[s.strip() for s in text.splitlines() if s.strip() and not s.lstrip().startswith('#')]
    if not 2<=len(lines)<=3000 or any(len(s)>200 or any(c.isspace() for c in s) for s in lines):
        raise ValueError('TF list must contain 2–3000 single identifiers, one per line (no header)')
    if len(set(lines))!=len(lines): raise ValueError('Duplicate TF identifiers')
    return lines

def parse_gmt(text):
    terms={}
    for line in text.splitlines():
        if not line.strip(): continue
        parts=line.split('\t')
        if len(parts)<3 or not parts[0].strip() or parts[0] in terms:
            raise ValueError('GMT requires unique term, description, and gene IDs on each tab-delimited line')
        if len(parts[0])>500 or any(not g or g.strip()!=g or len(g)>200 for g in parts[2:]):
            raise ValueError('Invalid GMT identifier')
        terms[parts[0]]=set(parts[2:])
        if len(terms)>10000: raise ValueError('Too many GMT terms')
    if not terms: raise ValueError('Empty GMT')
    return terms

def bh(p):
    p=np.asarray(p,dtype=float)
    if len(p)==0:return p
    order=np.argsort(p,kind='stable')
    adjusted=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    out=np.empty_like(p);out[order]=np.minimum(adjusted,1)
    return out

def ora(query,background,terms):
    universe=set(background)
    q=set(query)&universe
    if not q: raise ValueError('No marker IDs matched the retained gene background')
    rows=[]
    for term,ids in terms.items():
        eligible=ids&universe
        if not 5<=len(eligible)<=500: continue
        hits=q&eligible
        rows.append({'term':term,'overlap':len(hits),'set_size':len(eligible),'query_size':len(q),
                     'background_size':len(universe),'p_value':float(hypergeom.sf(len(hits)-1,len(universe),len(eligible),len(q))),
                     'overlap_genes':';'.join(sorted(hits))})
    if not rows: raise ValueError('No GMT terms have 5–500 exact-ID genes in the retained background')
    table=pd.DataFrame(rows);table['p_adjusted']=bh(table.p_value)
    table['fold_enrichment']=(table.overlap/table.query_size)/(table.set_size/table.background_size)
    return table.sort_values(['p_adjusted','p_value','term'],kind='stable').reset_index(drop=True)
