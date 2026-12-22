"""Bounded processed sparse count input and deterministic modality representations."""
import gzip
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

MAX_CELLS=20000
MAX_FEATURES=300000
MAX_NNZ=5_000_000
REQUIRED=('atac_matrix.mtx','atac_peaks.tsv','atac_barcodes.tsv')
RNA=('rna_matrix.mtx','rna_genes.tsv','rna_barcodes.tsv')

def open_text(p):
    return (gzip.open if p.name.endswith('.gz') else open)(p,'rt',encoding='utf-8-sig',newline='')

def lines(p,limit):
    with open_text(p) as f:
        for i in range(limit+1):
            line=f.readline(4097)
            if not line:break
            if len(line)>4096 or i==limit:raise ValueError('Input text exceeds row/line bounds')
            yield line.rstrip('\r\n')

def ids(p,kind):
    output=[]
    for line in lines(p,MAX_CELLS if kind=='barcode' else MAX_FEATURES):
        a=line.split('\t')
        if kind=='peak':
            if len(a)!=3 or not re.fullmatch(r'[A-Za-z0-9_.-]+',a[0]) or not all(v.isdecimal() for v in a[1:]) or not 0<=int(a[1])<int(a[2]):raise ValueError('Peak rows require chromosome, start, end (BED coordinates)')
            value=f'{a[0]}:{int(a[1])}-{int(a[2])}'
        else:
            if (kind=='barcode' and len(a)!=1) or (kind=='gene' and not (len(a)==1 or len(a)==3 and a[2]=='Gene Expression')):raise ValueError('Barcode: one column; gene: one ID or 10x Gene Expression triple')
            value=a[0]
        if not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.:+/()#-]{0,159}',value):raise ValueError('Malformed exact identifier')
        output.append(value)
    if not output or len(output)!=len(set(output)):raise ValueError('Blank or duplicate feature/cell IDs')
    return output

def read_header(f):
    if f.readline(4097).strip().lower()!='%%matrixmarket matrix coordinate integer general':raise ValueError('Require Matrix Market coordinate integer general')
    for _ in range(1000):
        line=f.readline(4097)
        if len(line)>4096 or not line:raise ValueError('Invalid Matrix Market dimensions')
        if line.startswith('%'):continue
        n,m,k=map(int,line.split())
        if not 1<=n<=MAX_FEATURES or not 1<=m<=MAX_CELLS or not 1<=k<=MAX_NNZ:raise ValueError('Matrix exceeds feature, cell or nonzero bounds')
        return n,m,k
    raise ValueError('Too many header lines')

def inspect_modality(paths,kind):
    feat=ids(paths[1],'peak' if kind=='atac' else 'gene');cells=ids(paths[2],'barcode')
    with open_text(paths[0]) as f:n,m,k=read_header(f)
    if (n,m)!=(len(feat),len(cells)):raise ValueError('Matrix orientation/feature/barcode counts disagree')
    return feat,cells,k

def load_modality(paths,kind):
    feat,cells,k=inspect_modality(paths,kind)
    with open_text(paths[0]) as f:
        n,m,nz=read_header(f)
        row=np.empty(nz,dtype=np.int32);col=np.empty(nz,dtype=np.int32);val=np.empty(nz,dtype=np.float64)
        for i in range(nz):
            line=f.readline(4097)
            if not line or len(line)>4096:raise ValueError('Truncated or oversized Matrix Market entry')
            r,c,v=map(int,line.split())
            if not 1<=r<=n or not 1<=c<=m or not 1<=v<=2**31-1:raise ValueError('Invalid coordinate or nonpositive count')
            row[i]=c-1;col[i]=r-1;val[i]=v
        if f.read(1):raise ValueError('Additional entries after declared nonzeros')
    x=sparse.csr_matrix((val,(row,col)),shape=(m,n))
    if x.nnz!=nz:raise ValueError('Duplicate matrix coordinates; consolidate explicitly before import')
    return x,feat,cells

def paired_order(atac,rna):
    if len(set(atac))!=len(atac) or len(set(rna))!=len(rna) or set(atac)!=set(rna):raise ValueError('Paired multiome requires identical exact cell ID sets (no silent intersection)')
    lookup={c:i for i,c in enumerate(rna)}
    return np.array([lookup[c] for c in atac])

def preprocess(x,peaks,cells,rna=None,genes=None,min_peaks=100,min_genes=100,min_cells=3):
    at=np.asarray(x.sum(axis=1)).ravel();ap=x.getnnz(axis=1)
    keep=(at>0)&(ap>=min_peaks)
    qc=pd.DataFrame({'cell_id':cells,'atac_total_peak_counts':at,'atac_detected_peaks':ap})
    if rna is not None:
        rt=np.asarray(rna.sum(axis=1)).ravel();rg=rna.getnnz(axis=1)
        keep&=(rt>0)&(rg>=min_genes);qc['rna_total_counts']=rt;qc['rna_detected_genes']=rg
    if keep.sum()<5:raise ValueError('Fewer than five cells after QC')
    # A feature filter can remove all features in a cell. Explicitly reject rather than silently change the cohort.
    a=x[keep];pk=a.getnnz(axis=0)>=min_cells;a=a[:,pk]
    if a.shape[1]<3 or (a.getnnz(axis=1)==0).any():raise ValueError('ATAC feature filtering left too few peaks or empty cells; review thresholds')
    r=None;gk=None
    if rna is not None:
        r=rna[keep];gk=r.getnnz(axis=0)>=min_cells;r=r[:,gk]
        if r.shape[1]<3 or (r.getnnz(axis=1)==0).any():raise ValueError('RNA feature filtering left too few genes or empty cells')
    qc['retained']=keep
    return a,r,qc,pk,gk

def lsi(x):
    from sklearn.decomposition import TruncatedSVD
    n,p=x.shape;total=np.asarray(x.sum(axis=1)).ravel()
    tf=sparse.diags(1/total)@x
    idf=np.log1p(n/x.getnnz(axis=0))
    z=tf.multiply(idf).tocsr()
    model=TruncatedSVD(n_components=min(31,n-1,p-1),random_state=0)
    scores=model.fit_transform(z)
    if not np.isfinite(scores).all():raise ValueError('Invalid LSI embedding')
    return scores,idf

def rna_pca(x):
    from sklearn.decomposition import PCA
    z=sparse.diags(10000/np.asarray(x.sum(axis=1)).ravel())@x
    z.data=np.log1p(z.data)
    variance=np.asarray(z.power(2).mean(axis=0)-np.square(z.mean(axis=0))).ravel()
    idx=np.argsort(-variance,kind='stable')[:min(1000,len(variance))]
    idx=idx[variance[idx]>1e-12]
    if len(idx)<2:raise ValueError('Too few variable RNA genes')
    return PCA(n_components=min(30,x.shape[0]-1,len(idx)),svd_solver='randomized',random_state=0).fit_transform(z[:,idx].toarray()),idx

def standardized(z):
    sd=z.std(axis=0);keep=sd>1e-12
    if not np.any(keep):raise ValueError('No variable embedding components')
    return (z[:,keep]-z[:,keep].mean(axis=0))/sd[keep]/np.sqrt(keep.sum())

def integrate(atac,rna=None):
    # Omit first LSI component by explicit fixed convention, not a depth-correction guarantee.
    a=standardized(atac[:,1:])
    return a if rna is None else np.concatenate([a,standardized(rna)],axis=1)
