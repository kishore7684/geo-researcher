from workspace_help import hint
"""Streamlit views for real, completed v2.7 single-cell runs."""
import io
import json
import requests
import numpy as np
import pandas as pd
import streamlit as st
import altair as alt
from backend.services.single_cell_results import dashboard_tables

def values(df):
    return alt.Data(values=df.replace({np.nan:None}).to_dict('records'))

def dashboard(api,info,files,get_file,download_all):
    rid=info['run_id']
    key='sc28_'+rid+'_'
    st.caption('Reviewed single-cell counts · Exploratory analysis, not a biological replication or cell-type diagnosis.')
    try:
        cells,sizes,qc,summary,checks,joined=dashboard_tables(files)
    except (ValueError,KeyError,TypeError) as exc:
        st.error(f'Cannot interpret the single-cell artifacts: {exc}')
        download_all(files)
        return
    a,b,c,d=st.columns(4)
    a.metric('Input cells',len(qc))
    b.metric('Retained cells',len(cells))
    c.metric('Retained genes',summary.get('retained_genes','Unknown'))
    d.metric('Leiden clusters',cells.cluster.nunique())
    a,b=st.columns(2)
    a.metric('Cells removed',int((~qc.retained).sum()))
    b.metric('ERCC features excluded',summary.get('ercc_features_excluded','Unknown'))
    if all(checks.values()):
        st.success('Cross-artifact checks passed: IDs, retained cell counts and cluster sizes agree. This is not scientific validation.')
    else:
        st.error('Cross-artifact inconsistency. Review tables before interpretation.')
    with st.expander('Artifact consistency checks'):
        st.dataframe(pd.DataFrame([{'Check':k,'Passed':v} for k,v in checks.items()]),hide_index=True,use_container_width=True)
    if not all(checks.values()):
        download_all(files);return
    overview,quality,marker,annotate,network,enrich,trajectory,communication,provenance=st.tabs(['Clusters & UMAP','Quality control','Marker genes','Cell types','GRN','Pathways','Trajectory','Communication','Methods & files'])
    with overview:
        st.subheader('Cell embedding')
        hint('UMAP')
        clusters=sorted(cells.cluster.unique(),key=lambda x:(0,int(x)) if x.isdigit() else (1,x))
        selected=st.multiselect('Show clusters',clusters,default=clusters,key=key+'clusters', help='Select clusters to display without changing the underlying analysis.')
        color=st.selectbox('Color by',['Cluster','Detected genes','Library size','ERCC percentage'],key=key+'color', help='Choose recorded cell metadata or cluster assignments for visualization, not inferred cell types.')
        plot=joined.loc[joined.cluster.isin(selected)].copy()
        st.caption(f'{len(plot):,} cells selected of {len(cells):,}. Hover to inspect individual cells.')
        if len(plot)>20000:
            plot=plot.sample(20000,random_state=0);st.caption('Embedding display sampled to 20,000 cells; exports and counts are complete.')
        tooltip=['cell_id:N','cluster:N','n_genes_by_counts:Q','total_counts:Q','pct_ercc:Q']
        col={'Cluster':'cluster:N','Detected genes':'n_genes_by_counts:Q','Library size':'total_counts:Q','ERCC percentage':'pct_ercc:Q'}[color]
        chart=alt.Chart(values(plot)).mark_circle(size=48,opacity=.78).encode(x=alt.X('umap1:Q',title='UMAP 1',scale=alt.Scale(zero=False)),y=alt.Y('umap2:Q',title='UMAP 2',scale=alt.Scale(zero=False)),
                      color=alt.Color(col,title=color),tooltip=tooltip).properties(height=480).interactive()
        st.altair_chart(chart,use_container_width=True)
        st.subheader('Cluster sizes')
        chart=alt.Chart(values(sizes)).mark_bar(color='#16857a').encode(x=alt.X('cluster:N',title='Leiden cluster',sort=clusters),y=alt.Y('n_cells:Q',title='Cells'),tooltip=['cluster:N','n_cells:Q']).properties(height=250)
        st.altair_chart(chart,use_container_width=True)
        st.dataframe(sizes,hide_index=True,use_container_width=True)
        st.download_button('Download selected cell assignments',cells.loc[cells.cluster.isin(selected)].to_csv(sep='\t',index=False).encode(),'selected_cells.tsv','text/tab-separated-values',key=key+'selected')
    with quality:
        st.subheader('Pre-filter cell quality')
        st.caption('QC was calculated after removing ERCC features but before rare-gene filtering; ERCC percentages use original total counts. No doublet, mitochondrial or batch QC was performed.')
        qcplot=qc.copy()
        if len(qcplot)>20000:
            qcplot=qcplot.sample(20000,random_state=0);st.caption('QC plots sampled; underlying QC table is complete.')
        c1,c2=st.columns(2)
        for slot,field,title in ((c1,'total_counts','Library size'),(c2,'n_genes_by_counts','Detected genes')):
            slot.altair_chart(alt.Chart(values(qcplot)).mark_bar(opacity=.8).encode(x=alt.X(field+':Q',bin=alt.Bin(maxbins=35),title=title),y=alt.Y('count():Q',title='Cells'),color=alt.Color('retained:N',title='Retained')).properties(height=240),use_container_width=True)
        st.altair_chart(alt.Chart(values(qcplot)).mark_circle(size=30,opacity=.55).encode(x=alt.X('total_counts:Q',title='Library size'),y=alt.Y('n_genes_by_counts:Q',title='Detected genes'),color='retained:N',tooltip=['cell_id:N','pct_ercc:Q']).properties(height=330).interactive(),use_container_width=True)
        st.altair_chart(alt.Chart(values(qcplot)).mark_bar(color='#16857a').encode(x=alt.X('pct_ercc:Q',bin=alt.Bin(maxbins=30),title='ERCC percentage'),y='count():Q').properties(height=220),use_container_width=True)
        st.dataframe(qc,hide_index=True,use_container_width=True)
    with marker:
        marker_panel(api,rid,key)
    from cell_annotation_dashboard import panel as annotation_panel
    with annotate:
        annotation_panel(api,rid,key,cells)
    from network_enrichment_dashboard import panel
    with network:
        panel(api,rid,'grn',key)
    with enrich:
        panel(api,rid,'enrichment',key)
    from trajectory_dashboard import panel as trajectory_panel
    with trajectory:
        trajectory_panel(api,rid,key,cells)
    from communication_dashboard import panel as communication_panel
    with communication:
        communication_panel(api,rid,key,cells)
    with provenance:
        st.subheader('Workflow parameters and provenance')
        st.json(summary)
        if 'methods.txt' in files: st.text(files['methods.txt'].decode('utf-8','replace'))
        if 'umap.png' in files: st.image(files['umap.png'],caption='Original static UMAP from completed execution')
        download_all(files)
        if 'analyzed.h5ad' in info.get('large_files',[]):
            if st.button('Prepare analyzed.h5ad download',key=key+'prepare_h5'):
                try:
                    st.session_state[key+'h5']=get_file(api,rid,'analyzed.h5ad')
                except (requests.RequestException,ValueError) as exc: st.error(str(exc))
            if key+'h5' in st.session_state:
                st.download_button('Download analyzed.h5ad',st.session_state[key+'h5'],'analyzed.h5ad','application/octet-stream',key=key+'h5download')

def marker_panel(api,rid,key):
    st.subheader('Exploratory cluster markers')
    hint('Leiden')
    st.warning('Cell-level Wilcoxon statistics characterize clusters; cells are not independent biological replicates, and cluster discovery uses the same data. Do not treat these p-values as validation or condition-level differential expression.')
    base=f'{api}/api/dynamic/results/{rid}/markers'
    try:
        resp=requests.get(base,timeout=15);resp.raise_for_status();state=resp.json()
        if state['status'] in ('not_started','failed','interrupted'):
            if state.get('error'): st.error(state['error'])
            if st.button('Run marker analysis offline',key=key+'run_markers'):
                resp=requests.post(base,timeout=30);resp.raise_for_status();state=resp.json()
        if state['status'] in ('queued','running'):
            st.info('Marker analysis is running in the existing isolated Scanpy image. You can refresh status below.')
            st.button('Refresh marker status',key=key+'refresh', help='Read saved progress and artifacts without launching a new analysis.')
            return
        if state['status']!='completed':return
        cache=key+'markers_'+state['job_id']
        if cache not in st.session_state:
            data={}
            for name in state['files']:
                resp=requests.get(base+'/file/'+name,timeout=30);resp.raise_for_status()
                if len(resp.content)>64*1024*1024: raise ValueError('Oversized marker artifact')
                data[name]=resp.content
            st.session_state[cache]=data
        data=st.session_state[cache]
        table=pd.read_csv(io.BytesIO(data['markers.tsv']),sep='\t',dtype={'cluster':str,'gene_id':str},keep_default_na=False)
        groups=sorted(table.cluster.unique())
        group=st.selectbox('Marker cluster',groups,key=key+'marker_group', help='Select a cluster for exploratory marker results, not a verified cell identity.')
        top=st.slider('Top ranked genes to display',5,100,20,key=key+'top')
        st.dataframe(table.loc[table.cluster==group].head(top),hide_index=True,use_container_width=True)
        st.image(data['marker_heatmap.png'],caption='Mean normalized log1p expression, gene-wise z-scores across clusters')
        with st.expander('Marker methods and limitations'): st.text(data['marker_methods.txt'].decode('utf-8','replace'))
        for name,content in data.items():
            st.download_button('Download '+name,content,name,'image/png' if name.endswith('.png') else 'text/plain',key=key+'marker_download_'+name)
    except (requests.RequestException,ValueError,KeyError) as exc:
        st.error(f'Marker analysis unavailable: {exc}')
        if getattr(exc,'response',None) is not None: st.code(exc.response.text)
