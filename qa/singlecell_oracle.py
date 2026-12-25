"""Trusted offline Scanpy reference/inspector; never given to the LLM."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse

INPUT=Path("/inputs")
OUTPUT=Path("/work")

def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)

def snapshot(a):
    assert 100<=a.n_obs<=320 and 201<=a.n_vars<=40000 and a.n_obs*a.n_vars<=12_800_000
    cells=np.asarray(a.obs_names,dtype=str);genes=np.asarray(a.var_names,dtype=str)
    assert len(set(cells))==len(cells) and len(set(genes))==len(genes)
    assert all(0<len(s)<=200 for s in list(cells)+list(genes))
    raw=dense(a.layers["counts"])
    norm=dense(a.X)
    assert raw.shape==norm.shape==a.shape
    assert np.isfinite(raw).all() and (raw>=0).all() and (raw==np.floor(raw)).all() and (raw<=2147483647).all()
    assert np.isfinite(norm).all() and (norm>=0).all()
    hvg=np.asarray(a.var["highly_variable"])
    assert hvg.shape==(a.n_vars,) and hvg.dtype.kind in "biu" and np.isin(hvg,[0,1]).all()
    graph=dense(a.obsp["connectivities"])
    distances=dense(a.obsp["distances"])
    pca=np.asarray(a.obsm["X_pca"]);umap=np.asarray(a.obsm["X_umap"])
    vr=np.asarray(a.uns["pca"]["variance_ratio"])
    assert graph.shape==distances.shape==(a.n_obs,a.n_obs)
    assert pca.shape==(a.n_obs,20) and umap.shape==(a.n_obs,2) and vr.shape==(20,)
    assert all(np.isfinite(x).all() for x in (graph,distances,pca,umap,vr))
    assert not a.obs["leiden"].isna().any()
    labels=np.asarray(a.obs["leiden"].astype(str),dtype=str)
    assert all(0<len(s)<=100 for s in labels)
    # All exported arrays are primitive, no pickle or untrusted object serialization.
    np.savez_compressed(OUTPUT/"snapshot.npz",cells=cells,genes=genes,counts=raw.astype(np.int32),
                        norm=norm.astype(np.float32),hvg=hvg.astype(bool),pca=pca.astype(np.float64),
                        variance=vr.astype(np.float64),graph=graph.astype(np.float32),
                        distances=distances.astype(np.float32),umap=umap.astype(np.float64),labels=labels)

def make_reference():
    import scanpy as sc
    import importlib.metadata as md
    df=pd.read_csv(INPUT/"singlecell_counts.tsv.gz",sep="\t",index_col=0,dtype={"gene_id":str},keep_default_na=False)
    genes=np.asarray(df.index.astype(str),dtype=str);cells=np.asarray(df.columns.astype(str),dtype=str)
    matrix=df.to_numpy(dtype=np.int32).T
    ercc=np.char.startswith(np.char.upper(genes),"ERCC-")
    x=sparse.csr_matrix(matrix[:,~ercc])
    a=ad.AnnData(x,obs=pd.DataFrame(index=cells),var=pd.DataFrame(index=genes[~ercc]))
    first=np.asarray((x>0).sum(axis=1)).ravel()>=20
    a=a[first].copy()
    keep=np.asarray((a.X>0).sum(axis=0)).ravel()>=3
    a=a[:,keep].copy()
    a=a[np.asarray(a.X.sum(axis=1)).ravel()>0].copy()
    a.layers["counts"]=a.X.copy()
    a.X=a.X.astype(np.float32)
    sc.pp.normalize_total(a,target_sum=10000)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a,flavor="seurat",n_top_genes=200,n_bins=20,subset=False)
    sc.pp.pca(a,n_comps=20,mask_var="highly_variable",zero_center=True,svd_solver="arpack",random_state=0)
    sc.pp.neighbors(a,n_neighbors=15,n_pcs=20,use_rep="X_pca",metric="euclidean",transformer=None,random_state=0)
    sc.tl.leiden(a,resolution=0.5,flavor="igraph",directed=False,n_iterations=2,random_state=0)
    sc.tl.umap(a,random_state=0,init_pos="spectral",min_dist=0.5,spread=1.0)
    snapshot(a)
    (OUTPUT/"versions.json").write_text(json.dumps({k:md.version(k) for k in ("scanpy","anndata","numpy","scipy","igraph","leidenalg","umap-learn")},indent=2))

if __name__=="__main__":
    if (INPUT/"processed.h5ad").is_file():
        snapshot(ad.read_h5ad(INPUT/"processed.h5ad"))
    else:
        make_reference()
