"""Trusted offline marker characterization of the completed v2.7 run."""
def main():
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from pathlib import Path
    from importlib.metadata import version
    a=ad.read_h5ad('/previous/cluster/analyzed.h5ad')
    if 'reviewed_workflow' not in a.uns or 'normalization' not in a.uns['reviewed_workflow'] or 'leiden' not in a.obs:
        raise ValueError('Missing trusted normalization or cluster metadata')
    labels=a.obs['leiden'].astype(str)
    a.obs['leiden']=pd.Categorical(labels)
    counts=labels.value_counts()
    groups=sorted(counts[(counts>=3)&(a.n_obs-counts>=3)].index)
    if not groups or len(counts)<2: raise ValueError('Need at least one cluster and rest with 3 cells each')
    if a.n_obs*a.n_vars>60_000_000: raise ValueError('Matrix exceeds marker analysis limits')
    if len(groups)>100: raise ValueError('Too many eligible clusters for bounded marker analysis')
    # Characterize clusters on normalized log1p X, not raw counts or PCA.
    sc.tl.rank_genes_groups(a,groupby='leiden',groups=groups,reference='rest',method='wilcoxon',
                            tie_correct=True,use_raw=False,corr_method='benjamini-hochberg',n_genes=min(100,a.n_vars))
    tables=[]
    selected=[]
    for k in groups:
        d=sc.get.rank_genes_groups_df(a,group=k).rename(columns={'names':'gene_id','scores':'score','logfoldchanges':'log2_fold_change','pvals':'p_value','pvals_adj':'p_adjusted'})
        d.insert(0,'cluster',k); d.insert(1,'rank',np.arange(1,len(d)+1))
        tables.append(d[['cluster','rank','gene_id','score','log2_fold_change','p_value','p_adjusted']])
        selected.extend(d.loc[(d.score>0)&(d.log2_fold_change>0),'gene_id'].head(3).tolist())
    pd.concat(tables,ignore_index=True).to_csv('/work/markers.tsv',sep='\t',index=False)
    genes=list(dict.fromkeys(selected))[:60]
    if not genes: raise ValueError('No positive ranked markers for heatmap')
    clusters=sorted(counts.index)
    means=pd.DataFrame([np.asarray(a[labels.to_numpy()==k,genes].X.mean(axis=0)).ravel() for k in clusters],index=clusters,columns=genes)
    means.to_csv('/work/marker_cluster_means.tsv',sep='\t',index_label='cluster')
    z=(means-means.mean(axis=0))/means.std(axis=0,ddof=0).replace(0,np.nan)
    z=z.fillna(0)
    fig,ax=plt.subplots(figsize=(max(8,min(20,.30*len(genes)+3)),max(4,min(20,.45*len(clusters)+2))))
    im=ax.imshow(z.to_numpy(),aspect='auto',cmap='RdBu_r',vmin=-2.5,vmax=2.5)
    ax.set_xticks(np.arange(len(genes)),genes,rotation=90,fontsize=7)
    ax.set_yticks(np.arange(len(clusters)),clusters,fontsize=8)
    ax.set(xlabel='Ranked genes',ylabel='Leiden cluster',title='Cluster-mean expression (gene-wise z-score)')
    fig.colorbar(im,ax=ax,label='z-score (display clipped ±2.5)')
    fig.savefig('/work/marker_heatmap.png',dpi=160,bbox_inches='tight'); plt.close(fig)
    Path('/work/marker_methods.txt').write_text(
        'Scanpy '+version('scanpy')+'; Wilcoxon rank-sum cluster versus rest, tie correction, BH per contrast. Top 100 ranked genes per eligible cluster. Clusters/rest require >=3 cells. Heatmap: up to 3 positive markers per eligible cluster, deduplicated and capped at 60; means of normalized log1p expression, gene-wise z-score across clusters. No expression imputation.\n'
        'Eligible clusters: '+', '.join(groups)+'\nSkipped clusters: '+', '.join(sorted(set(counts.index)-set(groups)))+'\n'
        'Exploratory descriptive markers only. Cell-level p-values are not independent biological-replicate inference; clusters were discovered from these data, so selection/circularity can inflate apparent significance. Not validated cell-type labels or biomarkers.\n',encoding='utf-8')
if __name__=='__main__': main()
