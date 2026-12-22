"""Explicit, researcher-reviewed count matrix clustering. Never auto-detect count provenance."""
import csv
import gzip
import json
import re
from pathlib import Path

PREFIX='reviewed single-cell counts:'
STAGES=[('preprocess','Validate count matrix and axes; build AnnData and QC.'),
        ('normalize','Normalize and log-transform verified counts.'),
        ('pca','Select variable genes and calculate PCA.'),
        ('neighbors','Construct nearest-neighbor graph.'),
        ('cluster','Run Leiden and UMAP.'),
        ('report','Write actual clustering artifacts and methods.')]

def requested(objective):
    return objective.strip().lower().startswith(PREFIX)

def parse(objective,inventory):
    parts=[p.strip() for p in objective.strip().split(':',1)[1].split('|')]
    if len(parts)!=4:
        raise ValueError('Use Reviewed single-cell counts: filename | genes_by_cells | UMI | cells=NUMBER')
    name,axis,units,expected=parts
    names=[x['name'] for x in inventory]
    if name not in names or not name.lower().endswith(('.txt','.tsv','.csv','.txt.gz','.tsv.gz','.csv.gz')):
        raise ValueError('Choose an exact staged tab/comma-delimited count matrix filename.')
    if axis!='genes_by_cells' or units not in ('UMI','read_counts'):
        raise ValueError('This reviewed workflow supports genes_by_cells with UMI or read_counts only.')
    m=re.fullmatch(r'cells=(\d+)',expected)
    if not m or not 3<=int(m.group(1))<=100000:
        raise ValueError('Supply reviewed expected cell count: cells=NUMBER (3 to 100000).')
    return {'file':name,'orientation':axis,'units':units,'cells':int(m.group(1))}

def load_counts(path,expected_cells):
    # Inspect original names before pandas can rename duplicate columns.
    import numpy as np
    import pandas as pd
    from scipy.sparse import csr_matrix
    delimiter=',' if path.name.lower().endswith(('.csv','.csv.gz')) else '\t'
    opener=gzip.open if path.name.lower().endswith('.gz') else open
    with opener(path,'rt',encoding='utf-8-sig',newline='') as f:
        line=f.readline(2*1024*1024+1)
        if not line or len(line)>2*1024*1024:
            raise ValueError('Empty or oversized header')
        header=next(csv.reader([line],delimiter=delimiter,strict=True))
    if len(header)!=expected_cells+1 or any(not h.strip() for h in header[1:]) or len(set(header[1:]))!=expected_cells:
        raise ValueError('Header cell count, blank label or duplicate cell identifier mismatch')
    # Validate physical row widths and source identifiers before pandas parsing.
    source_genes=[]
    seen=set()
    with opener(path,'rt',encoding='utf-8-sig',newline='') as f:
        f.readline(2*1024*1024+1)
        while True:
            line=f.readline(2*1024*1024+1)
            if not line: break
            if not line.strip(): continue
            if len(line)>2*1024*1024 or (len(source_genes)+1)*expected_cells>60_000_000:
                raise ValueError('Reviewed matrix exceeds inspection limits')
            row=next(csv.reader([line],delimiter=delimiter,strict=True))
            if len(row)!=len(header) or not row[0].strip() or row[0] in seen:
                raise ValueError('Inconsistent field count or blank/duplicate gene identifier')
            source_genes.append(row[0]); seen.add(row[0])
    # Force the identifier field to text; preserve gene symbols and leading zeroes.
    df=pd.read_csv(path,sep=delimiter,dtype={0:str},keep_default_na=False,index_col=0,
                   encoding='utf-8-sig',compression='infer',on_bad_lines='error')
    if list(df.columns)!=header[1:] or df.shape[1]!=expected_cells:
        raise ValueError('Parsed cell identifiers do not match source header')
    genes=df.index.astype(str)
    if list(genes)!=source_genes or not genes.is_unique or any(not g.strip() for g in genes):
        raise ValueError('Blank or duplicate gene identifiers')
    values=df.apply(pd.to_numeric,errors='raise').to_numpy(dtype=np.float64)
    if not np.isfinite(values).all() or (values<0).any() or (values!=np.floor(values)).any() or (values>np.iinfo(np.int32).max).any():
        raise ValueError('Expected finite nonnegative integer count values within int32 range')
    x=csr_matrix(values.T,dtype=np.int32)
    return x, list(df.columns), list(genes)

def save_h5ad(a,name):
    a.write_h5ad('/work/'+name,compression='gzip')

def read_stage(stage,name):
    import anndata as ad
    return ad.read_h5ad('/previous/'+stage+'/'+name)

def run_stage(stage,spec):
    import numpy as np
    import pandas as pd
    import anndata as ad
    import scanpy as sc
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import importlib.metadata
    if stage=='preprocess':
        x,cells,genes=load_counts(Path('/inputs')/spec['file'],spec['cells'])
        a=ad.AnnData(X=x,obs=pd.DataFrame(index=pd.Index(cells,dtype=str)),var=pd.DataFrame(index=pd.Index(genes,dtype=str)))
        assert a.shape==(len(cells),len(genes))
        ercc=np.asarray(a.var_names.str.upper().str.startswith('ERCC-'),dtype=bool)
        total=np.asarray(a.X.sum(axis=1)).ravel()
        spike=np.asarray(a.X[:,ercc].sum(axis=1)).ravel() if ercc.any() else np.zeros(a.n_obs)
        a.obs['total_counts_including_ercc']=total
        a.obs['ercc_counts']=spike
        a.obs['pct_ercc']=np.divide(100.0*spike,total,out=np.zeros_like(total,dtype=float),where=total>0)
        source_shape=[a.n_obs,a.n_vars]
        a=a[:,~ercc].copy()
        sc.pp.calculate_qc_metrics(a,percent_top=None,log1p=False,inplace=True)
        all_qc=a.obs.copy()
        all_qc['retained']=all_qc['total_counts']>0
        all_qc.to_csv('/work/cell_qc.tsv',sep='\t',index_label='cell_id')
        a=a[all_qc['retained'].to_numpy(),:].copy()
        # Modest explicit exploratory defaults: remove zero-library cells and genes detected in <3 cells.
        a=a[:,np.asarray((a.X>0).sum(axis=0)).ravel()>=3].copy()
        if min(a.shape)<3:
            raise ValueError('Too few cells/features after basic filtering')
        # Some cells may have no counts after rare-feature filtering.
        positive=np.asarray(a.X.sum(axis=1)).ravel()>0
        a=a[positive,:].copy()
        if min(a.shape)<3:
            raise ValueError('Insufficient nonzero cells after filtering')
        all_qc['retained']=all_qc.index.isin(a.obs_names)
        all_qc.to_csv('/work/cell_qc.tsv',sep='\t',index_label='cell_id')
        a.layers['counts']=a.X.copy()
        a.X=a.X.astype(np.float32)
        info={'source':spec['file'],'source_cells':source_shape[0],'source_features':source_shape[1],
              'reviewed_orientation':spec['orientation'],'reviewed_units':spec['units'],
              'ercc_features_excluded':int(ercc.sum()),'retained_cells':a.n_obs,'retained_genes':a.n_vars,
              'qc':'Removed ERCC features, zero-library cells, and genes detected in fewer than 3 cells; QC recorded before rare-gene filtering. Counts layer is unmodified counts of retained features/cells.'}
        a.uns['reviewed_workflow']=info
        Path('/work/qc_summary.json').write_text(json.dumps(info,indent=2),encoding='utf-8')
        save_h5ad(a,'prepared.h5ad')
    elif stage=='normalize':
        a=read_stage('preprocess','prepared.h5ad')
        sc.pp.normalize_total(a,target_sum=1e4)
        sc.pp.log1p(a)
        a.uns['reviewed_workflow']['normalization']='Total 10000 then natural log1p; no scaling.'
        save_h5ad(a,'normalized.h5ad')
    elif stage=='pca':
        a=read_stage('normalize','normalized.h5ad')
        sc.pp.highly_variable_genes(a,flavor='seurat',n_top_genes=min(2000,a.n_vars))
        nh=int(a.var['highly_variable'].sum())
        n=min(30,a.n_obs-1,nh-1)
        if n<2: raise ValueError('Too few variable genes/cells for PCA')
        sc.pp.pca(a,n_comps=n,mask_var='highly_variable',svd_solver='arpack',random_state=0)
        if not np.isfinite(a.obsm['X_pca']).all(): raise ValueError('Nonfinite PCA coordinates')
        a.uns['reviewed_workflow'].update({'hvg_count':nh,'pca_components':n})
        save_h5ad(a,'pca.h5ad')
    elif stage=='neighbors':
        a=read_stage('pca','pca.h5ad')
        n=min(15,a.n_obs-1)
        sc.pp.neighbors(a,n_neighbors=n,use_rep='X_pca',random_state=0)
        if 'connectivities' not in a.obsp or a.obsp['connectivities'].nnz==0: raise ValueError('Empty neighbor graph')
        a.uns['reviewed_workflow']['neighbors']=n
        save_h5ad(a,'neighbors.h5ad')
    elif stage=='cluster':
        a=read_stage('neighbors','neighbors.h5ad')
        sc.tl.leiden(a,resolution=0.5,flavor='igraph',directed=False,n_iterations=2,random_state=0)
        sc.tl.umap(a,random_state=0,init_pos='random' if a.n_obs<5 else 'spectral')
        if not np.isfinite(a.obsm['X_umap']).all() or a.obsm['X_umap'].shape!=(a.n_obs,2):
            raise ValueError('Invalid UMAP')
        a.uns['reviewed_workflow'].update({'leiden_resolution':0.5,'seed':0,'cluster_count':int(a.obs['leiden'].nunique())})
        save_h5ad(a,'analyzed.h5ad')
    elif stage=='report':
        a=read_stage('cluster','analyzed.h5ad')
        labels=a.obs['leiden'].astype(str)
        xy=a.obsm['X_umap']
        pd.DataFrame({'cell_id':a.obs_names,'cluster':labels.to_numpy(),'umap1':xy[:,0],'umap2':xy[:,1]}).to_csv('/work/cluster_assignments.tsv',sep='\t',index=False)
        labels.value_counts().rename_axis('cluster').rename('n_cells').to_csv('/work/cluster_sizes.tsv',sep='\t')
        fig,ax=plt.subplots(figsize=(9,7))
        for k in sorted(labels.unique()):
            mask=(labels==k).to_numpy()
            ax.scatter(xy[mask,0],xy[mask,1],s=9,alpha=.8,label=k)
        ax.set(xlabel='UMAP 1',ylabel='UMAP 2',title='Exploratory single-cell clusters')
        ax.legend(title='Leiden',loc='upper left',bbox_to_anchor=(1,1),fontsize=8,markerscale=2)
        fig.savefig('/work/umap.png',dpi=160,bbox_inches='tight'); plt.close(fig)
        info={k:(v.item() if isinstance(v,np.generic) else v) for k,v in a.uns['reviewed_workflow'].items()}
        info['package_versions']={k:importlib.metadata.version(k) for k in ('scanpy','anndata','numpy','scipy','leidenalg','umap-learn')}
        info['limitations']='Reviewed count provenance and orientation are user assertions. Exploratory defaults; no doublet detection, batch correction, mitochondrial threshold, cell type annotation or biological inference. Cluster identities and robustness require independent review.'
        Path('/work/methods.txt').write_text('\n'.join(f'{k}: {v}' for k,v in info.items())+'\n',encoding='utf-8')
    else: raise ValueError('Unknown stage')
    print('Trusted stage completed:',stage)

def script_for(stage,spec):
    if stage not in dict(STAGES): raise ValueError('Unknown stage')
    return Path(__file__).read_text(encoding='utf-8')+'\nif __name__ == "__main__":\n    run_stage('+repr(stage)+','+repr(spec)+')\n'

REQUIRED={'preprocess':{'prepared.h5ad','cell_qc.tsv','qc_summary.json'},
          'normalize':{'normalized.h5ad'},'pca':{'pca.h5ad'},'neighbors':{'neighbors.h5ad'},
          'cluster':{'analyzed.h5ad'},'report':{'cluster_assignments.tsv','cluster_sizes.tsv','umap.png','methods.txt'}}
