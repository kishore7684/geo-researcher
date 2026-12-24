"""Targeted static diagnostics for recurring model errors; not a sandbox or API verifier."""
import ast

BAD_IMPORTS = {
    'grnboost2': 'GRNBoost2 is a function: from arboreto.algo import grnboost2 (analysis only).',
    'genie3': 'GENIE3 is a function: from arboreto.algo import genie3.',
    'aucell': 'AUCell requires a separate supported pySCENIC environment; it is not installed.',
    'scenic': 'SCENIC is not an approved dependency profile; do not invent regulons.',
    'pyscenic': 'pySCENIC is not an approved dependency profile; do not invent regulons.',
}
BAD_CALLS = {
    'scanpy.normalize_total': 'Use sc.pp.normalize_total(adata), only for documented appropriate raw input.',
    'scanpy.log1p': 'Use sc.pp.log1p(adata), only if the input has not already been log transformed.',
    'scanpy.scale': 'Use sc.pp.scale(adata).',
    'scanpy.pca': 'Use sc.pp.pca(adata).',
    'scanpy.leiden': 'Use sc.tl.leiden(adata) after sc.pp.neighbors.',
    'scanpy.umap': 'Use sc.tl.umap(adata) after sc.pp.neighbors.',
    'scanpy.pp.high_pass_filter': 'No sc.pp.high_pass_filter; use documented sc.pp.filter_cells/filter_genes only with justified thresholds.',
    'anndata.read': 'Read H5AD with ad.read_h5ad; inspect delimited data with pandas.read_csv and construct ad.AnnData.',
    'anndata.write': 'Use adata.write_h5ad("/work/filename.h5ad").',
    'arboreto.algo.grnboost2.infer_tf_interactions': 'Call grnboost2(expression_data=matrix, tf_names=reviewed_tfs), not .infer_tf_interactions.',
    'arboreto.algo.genie3.infer_tf_interactions': 'Call genie3(expression_data=matrix, tf_names=reviewed_tfs).',
}
MUTATES = {'scanpy.pp.normalize_total','scanpy.pp.log1p','scanpy.pp.scale','scanpy.pp.pca','scanpy.pp.neighbors','scanpy.tl.pca','scanpy.tl.leiden','scanpy.tl.umap'}
INFERENCE = {'scanpy.tl.leiden','scanpy.tl.louvain','scanpy.tl.rank_genes_groups','scanpy.tl.umap','arboreto.algo.grnboost2','arboreto.algo.genie3','gseapy.enrich','gseapy.enrichr','gseapy.gsea','gseapy.prerank'}

def guidance(profiles, stage):
    notes=[]
    if 'single_cell' in profiles:
        notes.append('Scanpy: import scanpy as sc; import anndata as ad. For TXT.GZ inspect actual header/axis, then pandas.read_csv(sep="\\t", index_col=0); AnnData requires cells x genes. Verify units; never normalize/log again without evidence. Save via adata.write_h5ad.')
        if stage=='analysis':
            notes.append('sc.pp.pca(adata); sc.pp.neighbors(adata); sc.tl.leiden(adata); sc.tl.umap(adata). These mutate adata; do not assign their default returns.')
    if 'grn' in profiles:
        notes.append('GRNBoost2: from arboreto.algo import grnboost2; analysis only; call grnboost2(expression_data=cells_by_genes_dataframe, tf_names=reviewed_tf_list) under if __name__ == "__main__". No grnboost2 module. pySCENIC and AUCell require separate explicitly approved profiles; otherwise block unsupported inference.')
    if stage=='preprocess':
        notes.append('Only inspect/prepare/QC and record units and orientation; no clustering, GRN or enrichment.')
    return ' '.join(notes)

def check_python_api(code,stage,registered_imports=()):
    tree=ast.parse(code)
    aliases={}
    errors=[]
    def add(message):
        if message not in errors: errors.append(message)
    for node in ast.walk(tree):
        if isinstance(node,ast.Import):
            for a in node.names:
                root=a.name.split('.')[0]
                if root in BAD_IMPORTS and not (root in ('pyscenic','scenic','aucell') and root in registered_imports): add(BAD_IMPORTS[root])
                aliases[a.asname or root]=a.name if a.asname else root
        elif isinstance(node,ast.ImportFrom) and node.module and not node.level:
            root=node.module.split('.')[0]
            if root in BAD_IMPORTS and not (root in ('pyscenic','scenic','aucell') and root in registered_imports): add(BAD_IMPORTS[root])
            for a in node.names:
                if node.module=='arboreto' and a.name in ('grnboost2','genie3'):
                    add('Import '+a.name+' from arboreto.algo, not arboreto.')
                aliases[a.asname or a.name]=node.module+'.'+a.name
    def dotted(node):
        if isinstance(node,ast.Name): return aliases.get(node.id,node.id)
        if isinstance(node,ast.Attribute): return dotted(node.value)+'.'+node.attr
        return ''
    for node in ast.walk(tree):
        if not isinstance(node,ast.Call): continue
        name=dotted(node.func)
        if name in BAD_CALLS: add(BAD_CALLS[name])
        if name=='scanpy.pp.normalize_total' and any(k.arg=='group' for k in node.keywords):
            add('sc.pp.normalize_total has no group= argument.')
        if name=='scanpy.pp.normalize_total' and any(k.arg=='groupby' for k in node.keywords):
            add('sc.pp.normalize_total has no groupby= argument.')
        if stage!='analysis' and name in INFERENCE:
            add('Move '+name+' to analysis; '+stage+' must not run this inference.')
        if name in ('arboreto.algo.grnboost2','arboreto.algo.genie3'):
            tf=next((k.value for k in node.keywords if k.arg=='tf_names'),None)
            if tf is None or (isinstance(tf,ast.Constant) and (tf.value is None or tf.value=='all')):
                add('GRN requires explicit tf_names=reviewed_tf_list, not all genes or an invented list.')
        if name in ('anndata.read_h5ad','scanpy.read_h5ad') and node.args and isinstance(node.args[0],ast.Constant) and isinstance(node.args[0].value,str) and node.args[0].value.lower().endswith(('.txt','.txt.gz','.csv','.tsv','.csv.gz','.tsv.gz')):
            add('read_h5ad cannot read a text matrix; inspect delimiter and orientation, use pandas.read_csv.')
    for node in ast.walk(tree):
        if isinstance(node,(ast.Assign,ast.AnnAssign)) and isinstance(node.value,ast.Call):
            c=node.value
            if dotted(c.func) in MUTATES and not any(k.arg in ('copy','inplace') for k in c.keywords):
                add('Do not assign the default return of '+dotted(c.func)+'; mutate AnnData in place.')
    if errors:
        raise ValueError('API contract: '+' '.join(errors[:3]))
