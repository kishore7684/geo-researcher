"""Trusted sparse peak and paired RNA analysis; no raw sequencing or unpaired alignment."""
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
    from multiome_math import load_modality,paired_order,preprocess,lsi,rna_pca,integrate
    cfg=json.loads(Path('/inputs/config.json').read_text())
    paths=lambda prefix:[Path('/inputs')/n for n in cfg['files'][prefix]]
    x,peaks,cells=load_modality(paths('atac'),'atac')
    r=None;genes=None
    if cfg['paired']:
        r,genes,rc=load_modality(paths('rna'),'rna')
        if x.nnz+r.nnz>5_000_000:raise ValueError('Combined nonzero entry limit 5 million')
        r=r[paired_order(cells,rc)]
    a,r,qc,pk,gk=preprocess(x,peaks,cells,r,genes,cfg['min_peaks'],cfg['min_genes'],cfg['min_cells'])
    ids=qc.loc[qc.retained,'cell_id'].tolist()
    aa,idf=lsi(a)
    rr,idx=rna_pca(r) if r is not None else (None,None)
    joint=integrate(aa,rr)
    # Embedding-only AnnData, intentionally not represented as gene expression.
    obj=ad.AnnData(X=joint.astype(np.float32),obs=pd.DataFrame(index=ids))
    obj.var_names=[f'latent_{i+1}' for i in range(joint.shape[1])]
    obj.obsm['X_atac_lsi']=aa.astype(np.float32)
    if rr is not None:obj.obsm['X_rna_pca']=rr.astype(np.float32)
    reps={'atac':integrate(aa)}
    if rr is not None:
        from multiome_math import standardized
        reps.update(rna=standardized(rr),integrated=joint)
    tables=pd.DataFrame({'cell_id':ids})
    for mode,rep in reps.items():
        tmp=ad.AnnData(X=rep.astype(np.float32),obs=pd.DataFrame(index=ids))
        sc.pp.neighbors(tmp,n_neighbors=min(15,len(ids)-1),use_rep='X',random_state=0)
        sc.tl.leiden(tmp,resolution=.5,flavor='igraph',directed=False,n_iterations=2,random_state=0)
        sc.tl.umap(tmp,random_state=0,init_pos='random')
        xy=tmp.obsm['X_umap']
        if not np.isfinite(xy).all():raise ValueError('Invalid embedding')
        tables[mode+'_umap1']=xy[:,0];tables[mode+'_umap2']=xy[:,1];tables[mode+'_cluster']=tmp.obs['leiden'].astype(str).to_numpy()
        obj.obsm['X_umap_'+mode]=xy;obj.obs[mode+'_cluster']=tmp.obs['leiden'].astype(str).to_numpy()
        fig,ax=plt.subplots(figsize=(8,6))
        for label in sorted(tables[mode+'_cluster'].unique()):
            mask=tables[mode+'_cluster']==label
            ax.scatter(xy[mask,0],xy[mask,1],s=10,label=label)
        ax.set(xlabel='UMAP 1',ylabel='UMAP 2',title=mode+' clustering');ax.legend(title='Leiden',fontsize=8)
        fig.savefig('/work/'+mode+'_umap.png',dpi=140,bbox_inches='tight');plt.close(fig)
    tables.to_csv('/work/cell_embeddings.tsv',sep='\t',index=False)
    qc.to_csv('/work/cell_qc.tsv',sep='\t',index=False)
    pd.DataFrame({'peak_id':np.asarray(peaks)[pk],'detected_cells':a.getnnz(axis=0),'total_counts':np.asarray(a.sum(axis=0)).ravel(),'idf':idf}).to_csv('/work/peak_qc.tsv.gz',sep='\t',index=False,compression='gzip')
    pd.DataFrame(aa,index=ids,columns=[f'LSI{i+1}' for i in range(aa.shape[1])]).to_csv('/work/lsi_scores.tsv.gz',sep='\t',index_label='cell_id',compression='gzip')
    if rr is not None:
        pd.DataFrame(rr,index=ids,columns=[f'PC{i+1}' for i in range(rr.shape[1])]).to_csv('/work/rna_pca.tsv.gz',sep='\t',index_label='cell_id',compression='gzip')
        pd.DataFrame({'gene_id':np.asarray(genes)[gk][idx]}).to_csv('/work/rna_pca_genes.tsv',sep='\t',index=False)
    depth=qc.loc[qc.retained,'atac_total_peak_counts'].to_numpy()
    corr=float(np.corrcoef(aa[:,0],np.log1p(depth))[0,1]) if depth.std()>0 and aa[:,0].std()>0 else None
    methods=dict(cfg,input_cells=len(cells),retained_cells=len(ids),retained_peaks=a.shape[1],retained_genes=None if r is None else r.shape[1],lsi1_depth_correlation=corr,
        scanpy_version=version('scanpy'),tfidf='TF=counts/cell peak count sum; IDF=log(1+n_cells/detected_cells); truncated SVD; first LSI excluded from graph',
        integration='Equal modality scaling of standardized LSI (excluding LSI1) and RNA PCA, concatenation; not WNN. RNA total 10000 log1p, top 1000 variance genes, centered PCA.',
        limitations='Processed peak-count matrix only. No alignment, peak calling, TSS enrichment, FRiP, fragment-length QC, doublet detection, differential accessibility, batch correction, promoter/gene links or cell-type assignment. Cell IDs and paired-assay identity are researcher reviewed. No linkage inferred for unpaired modalities.')
    Path('/work/multiome_methods.json').write_text(json.dumps(methods,indent=2,allow_nan=False),encoding='utf-8')
    obj.uns['representation']='Embedding-only object; X is latent standardized representation, NOT counts or gene expression.'
    obj.write_h5ad('/work/latent_embeddings.h5ad',compression='gzip')
if __name__=='__main__':main()
