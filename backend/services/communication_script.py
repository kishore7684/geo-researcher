"""Trusted offline ligand–receptor expression screening."""
def main():
    import json
    from pathlib import Path
    from importlib.metadata import version
    import numpy as np
    import pandas as pd
    import anndata as ad
    from scipy.sparse import issparse
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from communication_math import parse_reference,screen
    cfg=json.loads(Path('/inputs/config.json').read_text(encoding='utf-8'))
    refs=parse_reference(Path('/inputs/reference.tsv').read_text(encoding='utf-8'))
    a=ad.read_h5ad('/previous/cluster/analyzed.h5ad')
    if a.uns.get('reviewed_workflow',{}).get('normalization')!='Total 10000 then natural log1p; no scaling.' or 'leiden' not in a.obs:
        raise ValueError('Requires the reviewed total-10000 log1p normalization')
    if a.n_obs>20000 or a.n_obs*a.n_vars>60_000_000 or not a.var_names.is_unique or not a.obs_names.is_unique:raise ValueError('Invalid or oversized H5AD')
    labels=a.obs['leiden'].astype(str).to_numpy()
    report=pd.read_csv('/previous/report/cluster_assignments.tsv',sep='\t',dtype=str,keep_default_na=False)
    if report.cell_id.duplicated().any() or set(report.cell_id)!=set(a.obs_names):raise ValueError('Cell assignment mismatch')
    if not np.array_equal(report.set_index('cell_id').loc[a.obs_names,'cluster'].to_numpy(),labels):raise ValueError('Cluster assignment mismatch')
    genes=sorted(set(a.var_names)&{g for _,l,r in refs for g in l+r})
    # Keep only reference features; no densification of the full matrix.
    x=a[:,genes].X
    x=x.toarray() if issparse(x) else np.asarray(x)
    evidence,counts,coverage,arms=screen(x,genes,labels,refs,cfg['senders'],cfg['receivers'],cfg['threshold'],cfg['include_self'])
    for table,name in ((evidence,'interactions.tsv'),(counts,'communication_counts.tsv'),(coverage,'reference_coverage.tsv'),(arms,'arm_expression.tsv')):
        table.to_csv('/work/'+name,sep='\t',index=False)
    values=counts.pivot(index='sender',columns='receiver',values='candidate_count').reindex(index=cfg['senders'],columns=cfg['receivers'])
    fig,ax=plt.subplots(figsize=(max(5,.55*len(values.columns)+2),max(4,.5*len(values)+2)))
    im=ax.imshow(np.ma.masked_invalid(values.to_numpy(dtype=float)),cmap='Blues',vmin=0,aspect='auto')
    ax.set_xticks(range(len(values.columns)),values.columns,rotation=45,ha='right');ax.set_yticks(range(len(values)),values.index)
    for i in range(len(values)):
        for j in range(len(values.columns)):
            v=values.iloc[i,j]
            if np.isfinite(v):ax.text(j,i,str(int(v)),ha='center',va='center',fontsize=8,color='black' if v<max(1,counts.candidate_count.max())*.65 else 'white')
    ax.set(xlabel='Receiver cluster',ylabel='Sender cluster',title='Expression-supported candidate interactions')
    fig.colorbar(im,ax=ax,label='Candidate count');fig.savefig('/work/communication.png',dpi=150,bbox_inches='tight');plt.close(fig)
    methods=dict(cfg,anndata_version=version('anndata'),total_reference_pairs=len(refs),mapped_reference_pairs=int(coverage.mapped.sum()),
                 candidate_rows=len(evidence),evaluated_cluster_pairs=len(counts),minimum_cluster_cells=5,
                 expression='Inverse log1p of normalized counts, per-cell minimum across all required complex subunits, then mean across all cells in each cluster.',
                 detection='Fraction of cells in a cluster with every subunit detected (>0). Both arms must pass threshold.',
                 score='Geometric mean of sender ligand and receiver receptor mean normalized abundance.',
                 limitations='Exploratory expression-based candidate screen, not CellChat/CellPhoneDB or a calibrated score. No permutation, p-values, protein measurement, spatial proximity, biological-replicate model, agonist/antagonist logic or evidence of physical interaction. Missing genes may have been filtered, not absent biologically. Same-cluster signals do not prove autocrine signaling.')
    Path('/work/communication_methods.json').write_text(json.dumps(methods,indent=2),encoding='utf-8')
    print('Mapped interactions:',int(coverage.mapped.sum()),'candidate rows:',len(evidence))
if __name__=='__main__':main()
