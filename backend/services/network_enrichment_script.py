"""Offline trusted extensions. The job configuration is validated by the host."""
import json
from pathlib import Path
from importlib.metadata import version
from network_enrichment_math import parse_tf,parse_gmt,ora
import numpy as np
import pandas as pd
import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import sparse

def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)

def grn(a,cfg):
    from arboreto.core import infer_partial_network, SGBM_KWARGS, EARLY_STOP_WINDOW_LENGTH
    tf_ids=parse_tf(Path('/inputs/reference.txt').read_text(encoding='utf-8'))
    names=list(a.var_names.astype(str))
    index={g:i for i,g in enumerate(names)}
    x=a.X
    if a.n_obs<20 or a.n_obs*a.n_vars>60_000_000: raise ValueError('GRN pilot requires at least 20 cells and at most 60 million matrix entries')
    avg=np.asarray(x.mean(axis=0)).ravel()
    sq=x.multiply(x) if sparse.issparse(x) else np.square(x)
    var=np.maximum(np.asarray(sq.mean(axis=0)).ravel()-avg**2,0)
    eligible=[g for g in tf_ids if g in index and np.isfinite(var[index[g]]) and var[index[g]]>1e-9]
    eligible.sort(key=lambda g:(-float(var[index[g]]),g))
    tfs=eligible[:cfg['tf_limit']]
    if len(tfs)<2: raise ValueError('Fewer than two nonconstant TFs matched by exact identifier')
    hvg=a.var['highly_variable'].to_numpy(dtype=bool) if 'highly_variable' in a.var else np.ones(a.n_vars,dtype=bool)
    targets=[g for g in names if hvg[index[g]] and np.isfinite(var[index[g]]) and var[index[g]]>1e-9 and g not in tfs]
    targets.sort(key=lambda g:(-float(var[index[g]]),g))
    targets=targets[:cfg['target_limit']]
    if not targets: raise ValueError('No eligible variable non-TF targets')
    tf_matrix=dense(x[:,[index[g] for g in tfs]]).astype(np.float32)
    tables=[]; coverage=[]
    for target in targets:
        y=dense(x[:,index[target]]).ravel().astype(np.float32)
        # Same GBM kernel and default parameters used by Arboreto GRNBoost2; no Dask graph.
        edges=infer_partial_network(regressor_type='GBM',regressor_kwargs=dict(SGBM_KWARGS),
            tf_matrix=tf_matrix,tf_matrix_gene_names=tfs,target_gene_name=target,target_gene_expression=y,
            include_meta=False,early_stop_window_length=EARLY_STOP_WINDOW_LENGTH,seed=0)
        if not isinstance(edges,pd.DataFrame) or not {'TF','target','importance'}.issubset(edges.columns):
            raise ValueError('Unexpected Arboreto result for '+target)
        edges=edges[['TF','target','importance']].copy()
        edges['importance']=pd.to_numeric(edges.importance,errors='raise')
        if not np.isfinite(edges.importance).all() or (edges.importance<0).any() or not edges.TF.isin(tfs).all() or not edges.target.eq(target).all():
            raise ValueError('Invalid edge result')
        edges=edges.loc[edges.importance>0]
        coverage.append({'target':target,'positive_edges':len(edges)})
        if len(edges):tables.append(edges)
    if not tables: raise ValueError('No positive edges returned by Arboreto; check TF matching and compatibility')
    result=pd.concat(tables,ignore_index=True).sort_values(['target','importance','TF'],ascending=[True,False,True])
    if result.duplicated(['TF','target']).any(): raise ValueError('Duplicate TF-target edges')
    result['rank_within_target']=result.groupby('target').cumcount()+1
    result.to_csv('/work/grn_edges.tsv',sep='\t',index=False)
    pd.DataFrame(coverage).to_csv('/work/grn_target_coverage.tsv',sep='\t',index=False)
    pd.DataFrame({'TF':tf_ids,'status':['used' if t in tfs else 'eligible_not_selected' if t in eligible else 'constant' if t in index else 'not_matched' for t in tf_ids]}).to_csv('/work/grn_tf_coverage.tsv',sep='\t',index=False)
    fig,ax=plt.subplots(figsize=(8,5))
    # Number of positive edges; not a sum of importances across targets.
    counts=result.TF.value_counts().head(15).sort_values()
    ax.barh(counts.index,counts.values,color='#16857a');ax.set(xlabel='Positive inferred edges',title='TF out-degree within pilot target set')
    fig.savefig('/work/grn_summary.png',dpi=150,bbox_inches='tight');plt.close(fig)
    info={'reference':cfg['source'],'reference_sha256':cfg['reference_sha256'],'cells':a.n_obs,
          'TFs_supplied':len(tf_ids),'TFs_nonconstant_matched':len(eligible),'TFs_used':len(tfs),'targets_attempted':len(targets),
          'targets_with_positive_edges':sum(r['positive_edges']>0 for r in coverage),'edge_count':len(result),
          'algorithm':'Arboreto GRNBoost2 per-target GBM kernel; default parameters, seed 0; no Dask graph',
          'selection':'Global retained normalized log1p expression; exact-ID TFs ranked by variance, non-TF variable targets ranked by variance; bounded pilot.',
          'versions':{p:version(p) for p in ('arboreto','scikit-learn','anndata')},
          'limitations':'Predictive importance only; no sign, direct binding, causation, regulons, significance, or cell-type-specific inference. Empty targets are reported, including possible kernel failures. Not comparable scores across targets without additional validation.'}
    Path('/work/grn_methods.json').write_text(json.dumps(info,indent=2),encoding='utf-8')

def enrich(a,cfg):
    terms=parse_gmt(Path('/inputs/reference.txt').read_text(encoding='utf-8'))
    markers=pd.read_csv('/inputs/markers.tsv',sep='\t',dtype={'gene_id':str,'cluster':str},keep_default_na=False)
    if not {'cluster','gene_id','rank','score','log2_fold_change'}.issubset(markers): raise ValueError('Invalid marker table')
    f=markers[markers.cluster==cfg['cluster']].copy()
    for n in ('rank','score','log2_fold_change'):f[n]=pd.to_numeric(f[n],errors='coerce')
    f=f.loc[np.isfinite(f.score)&np.isfinite(f.log2_fold_change)&np.isfinite(f['rank'])&(f.score>0)&(f.log2_fold_change>0)].sort_values('rank')
    query=list(dict.fromkeys(f.gene_id))[:cfg['top_markers']]
    background=list(a.var_names.astype(str))
    table=ora(query,background,terms)
    table.to_csv('/work/enrichment.tsv',sep='\t',index=False)
    top=table.loc[table.overlap>0].head(15).sort_values('p_adjusted',ascending=False)
    fig,ax=plt.subplots(figsize=(9,max(3,.35*len(top)+1.5)))
    if len(top):
        ax.barh(top.term,-np.log10(np.maximum(top.p_adjusted,1e-300)),color='#16857a')
        ax.set(xlabel='−log10 BH-adjusted p-value',title='Offline pathway over-representation')
    else:
        ax.text(.5,.5,'No overlapping terms',ha='center',va='center',transform=ax.transAxes);ax.set_axis_off()
    fig.savefig('/work/enrichment.png',dpi=150,bbox_inches='tight');plt.close(fig)
    pd.DataFrame({'gene_id':query,'in_background':[g in set(background) for g in query]}).to_csv('/work/enrichment_query.tsv',sep='\t',index=False)
    info={'reference':cfg['source'],'reference_sha256':cfg['reference_sha256'],'cluster':cfg['cluster'],
          'marker_job_id':cfg['marker_job_id'],'query_genes':len(query),'matched_query_genes':len(set(query)&set(background)),'background_genes':len(background),
          'tested_terms':len(table),'method':'One-sided hypergeometric ORA; BH across all eligible terms including zero overlap. Gene sets restricted to 5–500 retained background genes. Exact identifiers, no silent conversion.',
          'limitations':'Descriptive cluster markers from the same data; no independent replicate inference. ORA is not ranked GSEA, pathway activation, or proof of mechanism.'}
    Path('/work/enrichment_methods.json').write_text(json.dumps(info,indent=2),encoding='utf-8')

def main():
    cfg=json.loads(Path('/inputs/config.json').read_text(encoding='utf-8'))
    a=ad.read_h5ad('/previous/cluster/analyzed.h5ad')
    if 'reviewed_workflow' not in a.uns or 'normalization' not in a.uns['reviewed_workflow'] or not a.var_names.is_unique:
        raise ValueError('Expected normalized reviewed run with unique feature identifiers')
    if cfg['kind']=='grn':grn(a,cfg)
    elif cfg['kind']=='enrichment':enrich(a,cfg)
    else:raise ValueError('Unknown extension')
if __name__=='__main__':main()
