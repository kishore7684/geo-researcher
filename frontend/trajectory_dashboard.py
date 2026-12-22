from workspace_help import hint
"""Trajectory dashboard with explicit root selection, offline jobs, and exports."""
import io
import json
import requests
import numpy as np
import pandas as pd
import altair as alt
import streamlit as st

def request(url,payload=None,params=None,raw=False):
    r=requests.get(url,params=params,timeout=60) if payload is None else requests.post(url,json=payload,timeout=30)
    r.raise_for_status()
    if raw:
        if len(r.content)>64*1024*1024:raise ValueError('Artifact exceeds size limit')
        return r.content
    return r.json()

def read(raw):
    return pd.read_csv(io.BytesIO(raw),sep='\t',dtype=str,keep_default_na=False)

def vals(frame):
    return alt.Data(values=frame.astype(object).where(pd.notna(frame),None).to_dict('records'))

def panel(api,rid,key,cells):
    key+='v211_';base=f'{api}/api/dynamic/results/{rid}/trajectory'
    st.subheader('Trajectory inference · PAGA and diffusion pseudotime')
    hint('Trajectory')
    st.warning('PAGA edges describe graph connectivity, not proven lineage or transition direction. DPT is relative to your selected root and does not represent elapsed time. Disconnected cells have no comparable pseudotime.')
    try:
        state=request(base)
        if state.get('status') in ('queued','running'):
            st.info('Running offline in original Scanpy environment.');st.button('Refresh trajectory status',key=key+'refresh', help='Read saved progress and artifacts without launching a new analysis.');return
        if state.get('error'):st.error(state['error'])
        if state.get('status')=='completed':
            jid=state['job_id'];cache=key+jid
            if cache not in st.session_state:
                st.session_state[cache]={n:request(base+'/file/'+n,params={'job_id':jid},raw=True) for n in state['files']}
            data=st.session_state[cache];methods=json.loads(data['trajectory_methods.json'])
            pt=read(data['pseudotime.tsv']);cluster=read(data['trajectory_clusters.tsv']);edges=read(data['paga_edges.tsv'])
            for col in ('umap1','umap2','pseudotime'):pt[col]=pd.to_numeric(pt[col],errors='coerce')
            for col in ('umap1','umap2','n_cells','reachable_cells','median_pseudotime','mean_pseudotime'):cluster[col]=pd.to_numeric(cluster[col],errors='coerce')
            edges['connectivity']=pd.to_numeric(edges.connectivity,errors='raise')
            a,b,c=st.columns(3);a.metric('Reachable cells',methods['reachable_cells']);b.metric('Outside component',methods['unreachable_cells']);c.metric('Graph components',methods['connected_components'])
            st.caption('Root: '+methods['root_cell_id']+' · Leiden '+methods['root_cluster'])
            pt['root']=pt.is_root=='True'
            enc=dict(x=alt.X('umap1:Q',title='UMAP 1',scale=alt.Scale(zero=False)),y=alt.Y('umap2:Q',title='UMAP 2',scale=alt.Scale(zero=False)))
            bg=alt.Chart(vals(pt[pt.reachable=='False'])).mark_circle(size=32,color='#b7b7b7').encode(**enc,tooltip=['cell_id:N','cluster:N'])
            fg=alt.Chart(vals(pt[pt.reachable=='True'])).mark_circle(size=36,opacity=.85).encode(**enc,color=alt.Color('pseudotime:Q',scale=alt.Scale(scheme='viridis',domain=[0,1]),title='Relative DPT'),tooltip=['cell_id:N','cluster:N','pseudotime:Q'])
            root=alt.Chart(vals(pt[pt.root])).mark_point(shape='diamond',size=170,filled=True,color='#f97316',stroke='black').encode(**enc,tooltip=['cell_id:N','cluster:N'])
            st.altair_chart((bg+fg+root).properties(height=480).interactive(),use_container_width=True)
            st.caption('Gray: outside root-connected component. Orange diamond: selected root.')
            st.subheader('PAGA connectivity')
            threshold=st.slider('Minimum displayed PAGA weight',0.,1.,.05,.05,key=cache+'threshold', help='Filter displayed graph connections by weight; not a statistical significance cutoff.')
            e=edges[edges.connectivity>=threshold].copy()
            pos=cluster.set_index('cluster')
            e['x']=e.source_cluster.map(pos.umap1);e['y']=e.source_cluster.map(pos.umap2)
            e['x2']=e.target_cluster.map(pos.umap1);e['y2']=e.target_cluster.map(pos.umap2)
            lines=alt.Chart(vals(e)).mark_rule(color='#64748b',opacity=.7).encode(x=alt.X('x:Q',title='UMAP 1 (centroids)',scale=alt.Scale(zero=False)),y=alt.Y('y:Q',title='UMAP 2 (centroids)',scale=alt.Scale(zero=False)),x2='x2:Q',y2='y2:Q',strokeWidth=alt.StrokeWidth('connectivity:Q',scale=alt.Scale(domain=[0,1],range=[.5,5]),legend=None),tooltip=['source_cluster:N','target_cluster:N','connectivity:Q'])
            nodes=alt.Chart(vals(cluster)).mark_circle(color='#237b83').encode(**enc,size=alt.Size('n_cells:Q',scale=alt.Scale(range=[60,350]),title='Cluster cells'),tooltip=['cluster:N','n_cells:Q','reachable_cells:Q','median_pseudotime:Q'])
            labels=alt.Chart(vals(cluster)).mark_text(dx=9,dy=-8).encode(**enc,text='cluster:N')
            st.altair_chart((lines+nodes+labels).properties(height=400).interactive(),use_container_width=True)
            st.caption('Nodes are cluster centroids on the existing UMAP. Undirected edges show PAGA weights, not cell movement. Slider changes only display.')
            st.dataframe(cluster,hide_index=True,use_container_width=True)
            st.dataframe(e[['source_cluster','target_cluster','connectivity']],hide_index=True,use_container_width=True)
            with st.expander('Methods and numerical checks'):
                st.json(methods);st.json(state.get('numerical_checks',{}))
            for name,content in data.items():st.download_button('Download '+name,content,name,'image/png' if name.endswith('.png') else 'text/plain',key=cache+'dl_'+name)
        with st.expander('Select a root and run trajectory',expanded=state.get('status')!='completed'):
            st.caption('Choose an exact cell ID based on biological evidence or label the root as exploratory. A different root may change the ordering.')
            group=st.selectbox('Root cluster',sorted(cells.cluster.unique()),key=key+'group', help='User-selected starting cluster for pseudotime, not an experimentally verified lineage origin.')
            available=cells.loc[cells.cluster==group,'cell_id'].tolist()
            root=st.selectbox('Root cell ID',available,index=None,placeholder='Select a root cell',key=key+'root_'+group, help='Exact cell identifier used as trajectory root.')
            reason=st.text_area('Root rationale (required)',key=key+'reason')
            confirmed=st.checkbox('I understand this root is a user-selected assumption, not a validated origin.',key=key+'confirm')
            if st.button('Run trajectory offline',key=key+'start'):
                if root is None or not reason.strip() or not confirmed:raise ValueError('Select a root, enter rationale and confirm')
                request(base,{'root_cell_id':root,'rationale':reason,'confirmed':confirmed});st.rerun()
    except (requests.RequestException,ValueError,KeyError,TypeError) as exc:
        st.error('Trajectory unavailable: '+str(exc))
        if getattr(exc,'response',None) is not None:st.code(exc.response.text)
