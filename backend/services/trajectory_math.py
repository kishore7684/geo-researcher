"""Numerical contracts shared by trusted script and tests."""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

def component_info(graph, root, n):
    graph=csr_matrix(graph,dtype=float)
    if graph.shape!=(n,n) or not 0<=root<n or not np.isfinite(graph.data).all() or (graph.data<0).any():
        raise ValueError('Invalid neighbor graph or root')
    graph.eliminate_zeros()
    graph=graph.maximum(graph.T)
    total,components=connected_components(graph,directed=False)
    mask=components==components[root]
    if mask.sum()<5:raise ValueError('Root connected component must contain at least five cells')
    return total,components,mask

def pseudotime_table(ids,labels,xy,components,mask,root,local_pt):
    pt=np.asarray(local_pt,dtype=float)
    if len(pt)!=int(mask.sum()) or not np.isfinite(pt).all() or (pt < -1e-7).any() or (pt > 1+1e-7).any():
        raise ValueError('Invalid DPT values within selected connected component')
    if not np.isclose(pt[np.flatnonzero(np.flatnonzero(mask)==root)[0]],0,atol=1e-7):
        raise ValueError('Root pseudotime is not zero')
    full=np.full(len(ids),np.nan);full[mask]=np.clip(pt,0,1)
    return pd.DataFrame({'cell_id':ids,'cluster':labels,'umap1':xy[:,0],'umap2':xy[:,1],
                         'component_id':components,'reachable':mask,'is_root':np.arange(len(ids))==root,
                         'pseudotime':full})

def paga_edges(groups,connectivities):
    w=csr_matrix(connectivities,dtype=float).toarray()
    if w.shape!=(len(groups),len(groups)) or not np.isfinite(w).all() or (w<0).any() or (w>1+1e-7).any() or not np.allclose(w,w.T,atol=1e-7):
        raise ValueError('Invalid undirected PAGA connectivity matrix')
    rows=[(groups[i],groups[j],min(float(w[i,j]),1.)) for i in range(len(groups)) for j in range(i+1,len(groups)) if w[i,j]>0]
    return pd.DataFrame(rows,columns=['source_cluster','target_cluster','connectivity'])

def summaries(table):
    return table.groupby('cluster',sort=True).agg(n_cells=('cell_id','size'),reachable_cells=('reachable','sum'),
          median_pseudotime=('pseudotime','median'),mean_pseudotime=('pseudotime','mean'),
          umap1=('umap1','mean'),umap2=('umap2','mean')).reset_index()
