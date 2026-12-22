"""Deterministic expression support screen, not a statistical communication model."""
import csv
import io
import itertools
import math
import numpy as np
import pandas as pd

def identifier(s):
    return isinstance(s,str) and 0<len(s)<=160 and s==s.strip() and s[0] not in '=+@-' and not any(ord(c)<32 or ord(c)==127 for c in s) and '|' not in s

def parse_reference(text):
    if not isinstance(text,str) or not 0<len(text.encode('utf-8'))<=1024*1024:raise ValueError('Reference must be at most 1 MiB')
    r=csv.reader(io.StringIO(text.lstrip('\ufeff')),delimiter='\t')
    if next(r,None)!=['interaction_id','ligand','receptor']:raise ValueError('Expected interaction_id<TAB>ligand<TAB>receptor')
    refs=[];ids=set();pairs=set()
    for row in r:
        if len(row)!=3 or not identifier(row[0]):raise ValueError('Invalid interaction reference row')
        arms=[]
        for arm in row[1:]:
            genes=arm.split('|')
            if not 1<=len(genes)<=4 or len(set(genes))!=len(genes) or not all(identifier(g) for g in genes):raise ValueError('Each arm must contain 1–4 distinct exact gene IDs separated by |')
            arms.append(tuple(sorted(genes)))
        a,b=arms
        if row[0] in ids or (a,b) in pairs:raise ValueError('Duplicate interaction ID or ligand–receptor pair')
        ids.add(row[0]);pairs.add((a,b));refs.append((row[0],a,b))
        if len(refs)>500:raise ValueError('Maximum 500 reference interactions')
    if not refs:raise ValueError('Reference is empty')
    return refs

def screen(x,genes,labels,refs,senders,receivers,threshold,include_self=False):
    """x is normalized log1p; genes identify columns, labels identify rows."""
    labels=np.asarray(labels,dtype=str);x=np.asarray(x,dtype=float)
    if x.shape!=(len(labels),len(genes)) or len(set(genes))!=len(genes) or not np.isfinite(x).all() or (x<0).any() or (x>np.log1p(10000)+1e-5).any():
        raise ValueError('Invalid normalized log1p matrix')
    if threshold not in (.1,.25,.5):raise ValueError('Invalid detection threshold')
    groups=list(dict.fromkeys(senders+receivers))
    if not groups or len(set(senders))!=len(senders) or len(set(receivers))!=len(receivers) or not senders or not receivers:
        raise ValueError('Select unique sender and receiver clusters')
    cells={g:np.flatnonzero(labels==g) for g in groups}
    if any(len(i)<5 for i in cells.values()):raise ValueError('Each selected cluster needs at least 5 cells')
    combinations=[(a,b) for a,b in itertools.product(senders,receivers) if include_self or a!=b]
    if not combinations or len(combinations)*len(refs)>50000:raise ValueError('Select at least one and at most 50,000 pair evaluations')
    idx={g:i for i,g in enumerate(genes)};refcov=[];mapped=[]
    for iid,lig,rec in refs:
        missing=sorted((set(lig)|set(rec))-set(idx))
        refcov.append((iid,'|'.join(lig),'|'.join(rec),not missing,'|'.join(missing)))
        if not missing:mapped.append((iid,lig,rec))
    lookup={};arm_rows=[]
    for arm in sorted({a for _,l,r in mapped for a in (l,r)}):
        # All subunits must be detected within the same cell. Min subunit abundance per cell.
        v=np.min(np.expm1(x[:,[idx[g] for g in arm]]),axis=1)
        for group,ix in cells.items():
            n=len(ix);det=int(np.count_nonzero(v[ix]>0));avg=float(v[ix].mean())
            lookup[(arm,group)]=(avg,det/n)
            arm_rows.append(('|'.join(arm),group,n,det,det/n,avg))
    rows=[];counts=[]
    for sender,receiver in combinations:
        hits=0
        for iid,lig,rec in mapped:
            ml,fl=lookup[(lig,sender)];mr,fr=lookup[(rec,receiver)]
            if fl>=threshold and fr>=threshold:
                rows.append((sender,receiver,iid,'|'.join(lig),'|'.join(rec),ml,mr,fl,fr,math.sqrt(ml*mr)))
                hits+=1
        counts.append((sender,receiver,len(mapped),hits))
    evidence=pd.DataFrame(rows,columns=['sender','receiver','interaction_id','ligand','receptor','ligand_mean','receptor_mean','ligand_fraction','receptor_fraction','support_score'])
    evidence=evidence.sort_values(['sender','receiver','support_score','interaction_id'],ascending=[True,True,False,True])
    return (evidence,pd.DataFrame(counts,columns=['sender','receiver','mapped_interactions','candidate_count']),
            pd.DataFrame(refcov,columns=['interaction_id','ligand','receptor','mapped','missing_genes']),
            pd.DataFrame(arm_rows,columns=['arm','cluster','n_cells','detected_cells','detected_fraction','mean_normalized_abundance']))
