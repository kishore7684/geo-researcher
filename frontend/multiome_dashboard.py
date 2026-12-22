from workspace_help import hint
import io
import json
import re
import requests
import numpy as np
import pandas as pd
import altair as alt
import streamlit as st

def request(url,payload=None,raw=False):
    r=requests.get(url,timeout=60) if payload is None else requests.post(url,json=payload,timeout=120)
    r.raise_for_status()
    if raw:
        if len(r.content)>64*1024*1024:raise ValueError('Artifact exceeds size limit')
        return r.content
    return r.json()

def dashboard(api):
    base=api+'/api/dynamic/multiome';key='v214_'
    st.header('scATAC-seq and paired RNA–ATAC')
    hint('ATAC / multiome analysis')
    st.caption('Processed sparse count matrices · TF-IDF / LSI · RNA PCA · Equal-modality integration baseline, not WNN.')
    try:
        with st.expander('Configure ATAC / paired multiome',expanded=False):
            st.caption('Matrix Market integer coordinate, features × cells. Exact filenames, each plain or .gz: atac_matrix.mtx, atac_peaks.tsv (3-column BED), atac_barcodes.tsv. Paired: rna_matrix.mtx, rna_genes.tsv, rna_barcodes.tsv. No headers in feature/barcode lists.')
            accession=st.text_input('GEO accession',key=key+'accession', help='Enter the GEO series identifier. The file directory and study must match.')
            directory=st.text_input('Local input directory inside accession folder',key=key+'dir')
            paired=st.checkbox('Paired RNA and ATAC measured in the same cells',key=key+'paired', help='Select only when matching cell identifiers are verified across modalities.')
            payload=dict(accession=accession,input_dir=directory,paired=paired)
            if st.button('Inspect matrix dimensions and cell IDs',key=key+'inspect'):
                st.session_state[key+'preview']=(payload,request(base+'/inspect',payload))
            cached=st.session_state.get(key+'preview')
            if cached and cached[0]==payload:
                st.json(cached[1])
                mp=st.number_input('Minimum detected ATAC peaks per cell',1,10000,100,key=key+'mp', help='Cells below this accessibility detection threshold are removed from the workflow.')
                mg=st.number_input('Minimum detected RNA genes per cell',1,10000,100,key=key+'mg',disabled=not paired, help='Cells below this expression detection threshold are removed.')
                mc=st.number_input('Minimum cells detecting a retained feature',1,100,3,key=key+'mc', help='Remove features detected in fewer than this many cells.')
                source=st.text_area('Matrix provenance, reference genome/build, assay and paired identity evidence',key=key+'source')
                confirm=st.checkbox('I reviewed feature orientation, raw nonnegative counts, peak coordinates, and paired cell identity if applicable.',key=key+'confirm')
                approve=st.checkbox('Approve trusted Scanpy dependency image preparation / reuse',key=key+'approve')
                if st.button('Run offline ATAC / multiome',key=key+'start'):
                    s=request(base+'/execute',dict(payload,min_peaks=mp,min_genes=mg,min_cells=mc,source=source,confirmed=confirm,approve=approve))
                    st.session_state[key+'rid']=s['run_id'];st.session_state[key+'open']=s['run_id'];st.rerun()
        rid=st.text_input('ATAC / multiome run ID',value=st.session_state.get(key+'rid',''),key=key+'open', help='Enter the exact 32-character ID from a previously saved execution of this type.')
        if st.button('Load / refresh ATAC run',key=key+'load', help='Read saved progress and artifacts without launching a new analysis.'):st.session_state[key+'rid']=rid.strip()
        selected=st.session_state.get(key+'rid')
        if not selected or selected!=rid.strip():return
        if not re.fullmatch('[a-f0-9]{32}',selected):raise ValueError('Invalid run ID')
        s=request(base+'/'+selected);st.write(f"{selected} · {s['status']} · {s['stage']}")
        if s.get('error'):st.error(s['error'])
        if s.get('tail'):
            with st.expander('Execution log'):st.code(s['tail'])
        if s['status']!='completed':return
        def file(n):return request(base+'/'+selected+'/file/'+n,raw=True)
        cache=key+selected
        if cache not in st.session_state:
            st.session_state[cache]={n:file(n) for n in ('cell_embeddings.tsv','cell_qc.tsv','multiome_methods.json')}
        data=st.session_state[cache];meta=json.loads(data['multiome_methods.json'])
        p=pd.read_csv(io.BytesIO(data['cell_embeddings.tsv']),sep='\t',dtype=str,keep_default_na=False)
        q=pd.read_csv(io.BytesIO(data['cell_qc.tsv']),sep='\t',dtype=str,keep_default_na=False)
        a,b,c=st.columns(3);a.metric('Input cells',meta['input_cells']);b.metric('Retained cells',len(p));c.metric('Retained peaks',meta['retained_peaks'])
        mode=st.selectbox('Embedding', ['atac','rna','integrated'] if meta['paired'] else ['atac'],key=key+'mode', help='Choose the saved ATAC, RNA or integrated latent representation; no new analysis is run.')
        for col in (mode+'_umap1',mode+'_umap2'):p[col]=pd.to_numeric(p[col],errors='raise')
        chart=alt.Chart(alt.Data(values=p[['cell_id',mode+'_umap1',mode+'_umap2',mode+'_cluster']].to_dict('records'))).mark_circle(size=40,opacity=.75).encode(x=alt.X(mode+'_umap1:Q',title='UMAP 1',scale=alt.Scale(zero=False)),y=alt.Y(mode+'_umap2:Q',title='UMAP 2',scale=alt.Scale(zero=False)),color=alt.Color(mode+'_cluster:N',title='Leiden'),tooltip=['cell_id:N',mode+'_cluster:N']).properties(height=450).interactive()
        st.altair_chart(chart,use_container_width=True)
        st.dataframe(p[mode+'_cluster'].value_counts().rename('cells').reset_index(),hide_index=True)
        with st.expander('QC and methods'):
            st.json(meta);st.json(s['numerical_checks']);st.dataframe(q,hide_index=True,use_container_width=True)
        st.caption('H5AD is an embedding-only object. X is standardized latent coordinates, not counts or expression.')
        name=st.selectbox('Artifact to download',s['files'],key=key+'artifact')
        dlkey=cache+'_download_'+name
        if st.button('Prepare selected download',key=key+'prepare'):st.session_state[dlkey]=file(name)
        if dlkey in st.session_state:st.download_button('Download '+name,st.session_state[dlkey],name,key=key+'dl')
    except (requests.RequestException,ValueError,KeyError,TypeError) as exc:
        st.error('ATAC / multiome unavailable: '+str(exc))
        if getattr(exc,'response',None) is not None:st.code(exc.response.text)
