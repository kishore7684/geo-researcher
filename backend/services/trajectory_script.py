"""Trusted offline Scanpy PAGA and root-component DPT; no prior artifact mutation."""
def main():
    import json
    from pathlib import Path
    from importlib.metadata import version
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from trajectory_math import component_info,pseudotime_table,paga_edges,summaries
    cfg=json.loads(Path('/inputs/config.json').read_text(encoding='utf-8'))
    a=ad.read_h5ad('/previous/cluster/analyzed.h5ad')
    if ('reviewed_workflow' not in a.uns or 'normalization' not in a.uns['reviewed_workflow'] or
        'neighbors' not in a.uns or 'leiden' not in a.obs or 'connectivities' not in a.obsp or 'distances' not in a.obsp or 'X_umap' not in a.obsm):
        raise ValueError('Missing trusted clustering or neighbor artifacts')
    if a.n_obs>20000 or a.n_obs*a.n_vars>60_000_000 or a.n_obs<5:raise ValueError('Matrix exceeds trajectory analysis bounds or too few cells')
    ids=a.obs_names.astype(str).tolist();labels=a.obs['leiden'].astype(str).to_numpy()
    xy=np.asarray(a.obsm['X_umap'])
    groups=sorted(set(labels))
    if len(groups)<2 or len(groups)>100 or len(set(ids))!=len(ids) or xy.shape!=(len(ids),2) or not np.isfinite(xy).all():raise ValueError('Invalid UMAP, cell IDs or number of clusters')
    report=pd.read_csv('/previous/report/cluster_assignments.tsv',sep='\t',dtype={'cell_id':str,'cluster':str},keep_default_na=False)
    if report.cell_id.duplicated().any() or set(report.cell_id)!=set(ids):raise ValueError('H5AD and report cell IDs differ')
    report=report.set_index('cell_id').loc[ids]
    if not np.array_equal(report.cluster.to_numpy(),labels) or not np.allclose(report[['umap1','umap2']].to_numpy(),xy,atol=1e-6):raise ValueError('H5AD and report clusters or UMAP differ')
    root=ids.index(cfg['root_cell_id'])
    if labels[root]!=cfg['root_cluster']:raise ValueError('Root cluster changed')
    n_components,components,mask=component_info(a.obsp['connectivities'],root,a.n_obs)
    # Full graph PAGA, no directed velocity or implied lineage.
    a.obs['leiden']=pd.Categorical(labels,categories=groups)
    sc.tl.paga(a,groups='leiden',model='v1.2',use_rna_velocity=False)
    edges=paga_edges(groups,a.uns['paga']['connectivities'])
    # Do not compare pseudotime between disconnected components. Preserve original graph.
    sub=a if mask.all() else a[mask].copy()
    sub.uns['iroot']=int(np.flatnonzero(np.flatnonzero(mask)==root)[0])
    n_diff=min(15,sub.n_obs-2);n_dcs=min(10,n_diff)
    sc.tl.diffmap(sub,n_comps=n_diff,random_state=0)
    sc.tl.dpt(sub,n_dcs=n_dcs,n_branchings=0)
    table=pseudotime_table(ids,labels,xy,components,mask,root,sub.obs['dpt_pseudotime'].to_numpy())
    summary=summaries(table)
    table.to_csv('/work/pseudotime.tsv',sep='\t',index=False,na_rep='')
    summary.to_csv('/work/trajectory_clusters.tsv',sep='\t',index=False,na_rep='')
    edges.to_csv('/work/paga_edges.tsv',sep='\t',index=False)
    fig,ax=plt.subplots(figsize=(8,6))
    if (~mask).any():ax.scatter(xy[~mask,0],xy[~mask,1],c='#b5b5b5',s=10,label='Outside root component')
    pts=ax.scatter(xy[mask,0],xy[mask,1],c=table.loc[mask,'pseudotime'],vmin=0,vmax=1,cmap='viridis',s=11)
    ax.scatter(*xy[root],marker='*',s=160,c='#f97316',edgecolors='black',label='Selected root',zorder=5)
    ax.set(xlabel='UMAP 1',ylabel='UMAP 2',title='Diffusion pseudotime (selected root component)');fig.colorbar(pts,ax=ax,label='Relative pseudotime');ax.legend(loc='best')
    fig.savefig('/work/pseudotime.png',dpi=150,bbox_inches='tight');plt.close(fig)
    # Plot PAGA weights using cluster centroids of *existing* UMAP, not a new embedding.
    fig,ax=plt.subplots(figsize=(8,6));pos=summary.set_index('cluster')
    for e in edges.itertuples(index=False):
        if e.connectivity<.05:continue
        x,y=pos.loc[e.source_cluster],pos.loc[e.target_cluster]
        ax.plot([x.umap1,y.umap1],[x.umap2,y.umap2],color='#64748b',alpha=.65,lw=.5+4*e.connectivity,zorder=1)
    ax.scatter(summary.umap1,summary.umap2,s=25+3*np.sqrt(summary.n_cells),color='#237b83',zorder=2)
    for r in summary.itertuples(index=False):ax.annotate(r.cluster,(r.umap1,r.umap2),xytext=(4,4),textcoords='offset points',fontsize=9)
    ax.set(xlabel='UMAP 1 (centroids)',ylabel='UMAP 2 (centroids)',title='PAGA connectivity (display weights ≥ 0.05)')
    fig.savefig('/work/paga.png',dpi=150,bbox_inches='tight');plt.close(fig)
    methods=dict(cfg,scanpy_version=version('scanpy'),anndata_version=version('anndata'),n_cells=len(ids),n_clusters=len(groups),
      connected_components=int(n_components),reachable_cells=int(mask.sum()),unreachable_cells=int((~mask).sum()),paga_positive_edges=len(edges),
      paga_model='v1.2',paga_display_threshold=.05,diffusion_components=n_diff,dpt_components=n_dcs,seed=0,
      limitations='PAGA measures undirected graph connectivity, not physical or temporal lineage. DPT is relative to the researcher-selected root and topology of the retained neighbor graph. Cells outside the root component have missing pseudotime. UMAP is only a display. No experimental time, direction, velocity, lineage or branching validation.')
    Path('/work/trajectory_methods.json').write_text(json.dumps(methods,indent=2),encoding='utf-8')
    print('PAGA edges:',len(edges),'DPT reachable:',int(mask.sum()),'of',len(ids))
if __name__=='__main__': main()
