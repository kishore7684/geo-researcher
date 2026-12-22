"""Explicit offline GRN pilot and cluster pathway analysis UI."""
import io
import json
import requests
import streamlit as st
import pandas as pd
import altair as alt
import numpy as np

def get_json(url):
    r=requests.get(url,timeout=20);r.raise_for_status();return r.json()

def get_data(url):
    r=requests.get(url,timeout=60);r.raise_for_status()
    if len(r.content)>64*1024*1024:raise ValueError('Artifact exceeds size limit')
    return r.content

def edge_view(table):
    # Bounded bipartite view; rank within each target, not across-target importance.
    d=table.sort_values(['rank_within_target','target','TF']).head(30).copy()
    if d.empty:return
    left=sorted(d.TF.unique());right=sorted(d.target.unique())
    ly={g:i/max(1,len(left)-1) for i,g in enumerate(left)}
    ry={g:i/max(1,len(right)-1) for i,g in enumerate(right)}
    d['x']=0.;d['x2']=1.;d['y']=d.TF.map(ly);d['y2']=d.target.map(ry)
    nodes=pd.DataFrame([{'name':g,'x':0.,'y':ly[g],'side':'TF'} for g in left]+[{'name':g,'x':1.,'y':ry[g],'side':'Target'} for g in right])
    x=alt.X('x:Q',axis=None,scale=alt.Scale(domain=[-.35,1.35]))
    y=alt.Y('y:Q',axis=None,scale=alt.Scale(domain=[-.08,1.08]))
    edges=alt.Chart(alt.Data(values=d.to_dict('records'))).mark_rule(color='#7996a1',opacity=.45).encode(x=x,x2='x2:Q',y=y,y2='y2:Q',tooltip=['TF:N','target:N','importance:Q','rank_within_target:Q'])
    points=alt.Chart(alt.Data(values=nodes.to_dict('records'))).mark_circle(size=70).encode(x=x,y=y,color='side:N',tooltip=['name:N','side:N'])
    names=alt.Chart(alt.Data(values=nodes.to_dict('records'))).mark_text(dx=8,align='left',fontSize=10).encode(x=x,y=y,text='name:N')
    st.altair_chart((edges+points+names).properties(height=max(320,18*max(len(left),len(right)))),use_container_width=True)
    st.caption('Up to 30 edges ordered by within-target rank; TFs left, targets right. Lines depict candidate predictions only.')

def panel(api,rid,kind,key):
    key+='v29_'+kind+'_'
    base=f'{api}/api/dynamic/results/{rid}/extensions/{kind}'
    is_grn=kind=='grn'
    st.subheader('GRNBoost2 pilot network' if is_grn else 'Local pathway over-representation')
    st.caption('All analysis runs offline. Gene identifiers must match the retained expression matrix exactly. No automatic gene-name conversion.')
    if is_grn:
        st.warning('Predictive TF–target importance only, not regulatory direction, direct binding, causal proof, regulons or statistical significance. Pilot targets are deliberately limited.')
    else:
        st.warning('Descriptive ORA of positive ranked markers, not ranked GSEA or proof of pathway activation. Cluster-derived marker statistics are not independent biological-replicate inference.')
    try:
        state=get_json(base)
        if state.get('status') in ('queued','preparing_dependencies','running'):
            st.info('Status: '+state['status']+'. First GRN installation may take several minutes.')
            st.button('Refresh status',key=key+'refresh', help='Read saved progress and artifacts without launching a new analysis.')
            return
        if state.get('error'):st.error(state['error'])
        if state.get('status')=='completed':
            cache=key+state['job_id']
            if cache not in st.session_state:
                st.session_state[cache]={n:get_data(base+'/file/'+n) for n in state['files']}
            data=st.session_state[cache]
            if is_grn:
                edges=pd.read_csv(io.BytesIO(data['grn_edges.tsv']),sep='\t',dtype={'TF':str,'target':str})
                stats=json.loads(data['grn_methods.json'])
                a,b,c=st.columns(3);a.metric('TFs used',stats['TFs_used']);b.metric('Targets attempted',stats['targets_attempted']);c.metric('Positive edges',len(edges))
                tf=st.selectbox('Filter TF', ['All']+sorted(edges.TF.unique()),key=key+'filter', help='Display inferred edges for a selected transcription factor.')
                table=edges if tf=='All' else edges[edges.TF==tf]
                edge_view(table)
                st.dataframe(table,hide_index=True,use_container_width=True)
                st.image(data['grn_summary.png'])
                with st.expander('TF and target coverage'):
                    st.dataframe(pd.read_csv(io.BytesIO(data['grn_tf_coverage.tsv']),sep='\t'),hide_index=True)
                    st.dataframe(pd.read_csv(io.BytesIO(data['grn_target_coverage.tsv']),sep='\t'),hide_index=True)
            else:
                table=pd.read_csv(io.BytesIO(data['enrichment.tsv']),sep='\t',keep_default_na=False)
                stats=json.loads(data['enrichment_methods.json'])
                a,b,c=st.columns(3);a.metric('Query genes',stats['query_genes']);b.metric('Tested pathways',len(table));c.metric('BH FDR < 0.05',int((table.p_adjusted<.05).sum()))
                st.dataframe(table,hide_index=True,use_container_width=True)
                st.image(data['enrichment.png'])
            with st.expander('Methods and limitations'):st.json(stats)
            for name,content in data.items():st.download_button('Download '+name,content,name,'image/png' if name.endswith('.png') else 'text/plain',key=key+'download_'+name)
        with st.expander('Configure a new analysis',expanded=state.get('status')!='completed'):
            if not is_grn:
                marker_url=f'{api}/api/dynamic/results/{rid}/markers'
                marker=get_json(marker_url)
                if marker.get('status')!='completed':
                    st.info('First complete the v2.8 Marker genes job.');return
                marker_key=key+'marker_'+marker['job_id']
                if marker_key not in st.session_state:
                    st.session_state[marker_key]=sorted(pd.read_csv(io.BytesIO(get_data(marker_url+'/file/markers.tsv')),sep='\t',dtype={'cluster':str}).cluster.unique())
                cluster=st.selectbox('Marker cluster',st.session_state[marker_key],key=key+'cluster', help='Select a cluster for exploratory marker results, not a verified cell identity.')
                top=st.selectbox('Maximum positive ranked markers',[20,50,100],index=1,key=key+'top')
            else:
                cluster='';top=50
            reference=st.file_uploader('Reviewed TF identifiers (one per line, no header)' if is_grn else 'Reviewed local gene sets (GMT)',type=['txt','tsv'] if is_grn else ['gmt','txt'],key=key+'reference')
            source=st.text_input('Reference source, species, ID namespace and release',key=key+'source')
            reviewed=st.checkbox('I verified the reference organism and exact gene identifier namespace.',key=key+'reviewed')
            if is_grn:
                tf_limit=st.selectbox('Maximum TFs (by expression variance)',[20,50,100],key=key+'tf', help='Limit candidate transcription factors by expression variance to bound compute; may miss less variable regulators.')
                target_limit=st.selectbox('Maximum non-TF target genes (by expression variance)',[10,20,50],key=key+'targets', help='Limit target genes to bound compute; not a complete regulatory network.')
                approve=st.checkbox('Approve Single-cell + Arboreto installation if the combined image is not cached.',key=key+'approve')
            else:
                tf_limit=20;target_limit=10;approve=False
            if st.button('Start offline analysis',key=key+'start'):
                if not reference or reference.size>4*1024*1024:raise ValueError('Upload a nonempty reference no larger than 4 MiB')
                payload={'reference':reference.getvalue().decode('utf-8-sig'),'source':source,'reviewed':reviewed,'approve_dependencies':approve,
                         'tf_limit':tf_limit,'target_limit':target_limit,'cluster':cluster,'top_markers':top}
                r=requests.post(base,json=payload,timeout=30);r.raise_for_status()
                st.success('Extension queued. Refresh status.')
                st.button('Refresh new job',key=key+'refresh_new', help='Read saved progress and artifacts without launching a new analysis.')
    except (requests.RequestException,ValueError,KeyError,UnicodeDecodeError) as exc:
        st.error(str(exc))
        if getattr(exc,'response',None) is not None:st.code(exc.response.text)
