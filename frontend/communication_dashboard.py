from workspace_help import hint
"""Interactive sender/receiver screening with reviewed local reference."""
import io
import json
import requests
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

def read(data):
    return pd.read_csv(io.BytesIO(data),sep='\t',dtype=str,keep_default_na=False)

def vals(df):
    return alt.Data(values=df.to_dict('records'))

def network(counts):
    # Split roles into two axes; identical cluster IDs can occupy both roles.
    left=sorted(counts.sender.unique());right=sorted(counts.receiver.unique())
    ly={k:i/max(1,len(left)-1) for i,k in enumerate(left)}
    ry={k:i/max(1,len(right)-1) for i,k in enumerate(right)}
    e=counts[counts.candidate_count>0].copy()
    e['x']=0.;e['x2']=1.;e['y']=e.sender.map(ly);e['y2']=e.receiver.map(ry)
    nodes=pd.DataFrame([{'cluster':k,'x':0.,'y':v,'role':'Sender'} for k,v in ly.items()]+[{'cluster':k,'x':1.,'y':v,'role':'Receiver'} for k,v in ry.items()])
    x=alt.X('x:Q',axis=None,scale=alt.Scale(domain=[-.25,1.3]))
    y=alt.Y('y:Q',axis=None,scale=alt.Scale(domain=[-.08,1.08]))
    lines=alt.Chart(vals(e)).mark_rule(opacity=.45,color='#547b90').encode(x=x,x2='x2:Q',y=y,y2='y2:Q',strokeWidth=alt.StrokeWidth('candidate_count:Q',scale=alt.Scale(range=[1,8]),legend=None),tooltip=['sender:N','receiver:N','candidate_count:Q'])
    circles=alt.Chart(vals(nodes)).mark_circle(size=110).encode(x=x,y=y,color='role:N',tooltip=['cluster:N','role:N'])
    names=alt.Chart(vals(nodes)).mark_text(dx=10,align='left').encode(x=x,y=y,text='cluster:N')
    st.altair_chart((lines+circles+names).properties(height=max(250,24*max(len(left),len(right)))),use_container_width=True)
    st.caption('Left → right shows ligand-producing candidate sender and receptor-expressing candidate receiver; edge width is number of passing reference pairs, not signal strength.')

def panel(api,rid,key,cells):
    key+='v212_';base=f'{api}/api/dynamic/results/{rid}/communication'
    st.subheader('Ligand–receptor expression screening')
    hint('Cell communication')
    st.warning('Exploratory expression support only. No evidence of physical signaling, spatial proximity, protein abundance, causal effects or statistical significance. Cluster identities remain subject to review.')
    try:
        state=request(base)
        if state.get('status') in ('queued','running'):
            st.info('Running in original pinned Scanpy environment.');st.button('Refresh communication status',key=key+'refresh', help='Read saved progress and artifacts without launching a new analysis.');return
        if state.get('error'):st.error(state['error'])
        if state.get('status')=='completed':
            cache=key+state['job_id']
            if cache not in st.session_state:st.session_state[cache]={n:request(base+'/file/'+n,params={'job_id':state['job_id']},raw=True) for n in state['files']}
            data=st.session_state[cache];methods=json.loads(data['communication_methods.json'])
            counts=read(data['communication_counts.tsv']);e=read(data['interactions.tsv']);coverage=read(data['reference_coverage.tsv'])
            for c in ('candidate_count','mapped_interactions'):counts[c]=pd.to_numeric(counts[c],errors='raise')
            for c in ('support_score','ligand_mean','receptor_mean','ligand_fraction','receptor_fraction'):e[c]=pd.to_numeric(e[c],errors='raise')
            a,b,c=st.columns(3);a.metric('Mapped reference pairs',methods['mapped_reference_pairs']);b.metric('Candidate rows',len(e));c.metric('Evaluated cluster pairs',len(counts))
            if e.empty:st.info('No candidates passed. Inspect reference coverage and detection thresholds; this does not prove absence of communication.')
            st.image(data['communication.png'],caption='Counts of passing reference interactions; blank cells were not evaluated.')
            network(counts)
            s=st.selectbox('Sender filter',['All']+sorted(counts.sender.unique()),key=cache+'sender', help='Filter the displayed inferred sender clusters.')
            r=st.selectbox('Receiver filter',['All']+sorted(counts.receiver.unique()),key=cache+'receiver', help='Filter the displayed inferred receiver clusters.')
            shown=e
            if s!='All':shown=shown[shown.sender==s]
            if r!='All':shown=shown[shown.receiver==r]
            shown=shown.sort_values('support_score',ascending=False)
            st.dataframe(shown,hide_index=True,use_container_width=True)
            with st.expander('Reference coverage and arm expression'):
                st.dataframe(coverage,hide_index=True,use_container_width=True)
                arms=read(data['arm_expression.tsv'])
                st.dataframe(arms,hide_index=True,use_container_width=True)
            with st.expander('Methods and checks'):
                st.json(methods);st.json(state.get('numerical_checks',{}))
            for name,content in data.items():st.download_button('Download '+name,content,name,'image/png' if name.endswith('.png') else 'text/plain',key=cache+'dl_'+name)
        with st.expander('Configure communication screen',expanded=state.get('status')!='completed'):
            st.caption('Reference must be a curated species- and namespace-matched TSV. Use exact gene identifiers. For mandatory complex subunits, separate IDs with |. Only fully matched interactions are screened.')
            st.download_button('Download placeholder format',b'interaction_id\tligand\treceptor\nPAIR_1\tGENE_A\tGENE_B\nPAIR_2\tGENE_C|GENE_D\tGENE_E\n','communication_reference_template.tsv','text/plain',key=key+'template')
            ref=st.file_uploader('Ligand–receptor reference TSV',type=['tsv','txt'],key=key+'ref', help='Upload documented organism-matched ligand/receptor interaction definitions.')
            source=st.text_input('Reference source, version, species and ID namespace',key=key+'source')
            sizes=cells.cluster.value_counts()
            groups=sorted(sizes[sizes>=5].index)
            senders=st.multiselect('Sender clusters',groups,default=groups if len(groups)<=10 else [],key=key+'senders', help='Select candidate ligand-expressing cell clusters.')
            receivers=st.multiselect('Receiver clusters',groups,default=groups if len(groups)<=10 else [],key=key+'receivers', help='Select candidate receptor-expressing cell clusters.')
            threshold=st.selectbox('Minimum fraction co-detecting all arm subunits',[.1,.25,.5],format_func=lambda a:f'{a:.0%}',key=key+'threshold', help='Minimum fraction of cells expressing every required ligand or receptor subunit.')
            include_self=st.checkbox('Include same-cluster sender/receiver pairs',key=key+'self')
            confirmed=st.checkbox('I reviewed the reference organism, gene namespace, and interaction definitions.',key=key+'confirm')
            if st.button('Run communication screen offline',key=key+'start'):
                if ref is None or not 0<ref.size<=1024*1024:raise ValueError('Upload reference up to 1 MiB')
                request(base,{'reference':ref.getvalue().decode('utf-8-sig'),'source':source,'confirmed':confirmed,
                    'senders':senders,'receivers':receivers,'threshold':threshold,'include_self':include_self});st.rerun()
    except (requests.RequestException,ValueError,KeyError,TypeError) as exc:
        st.error('Communication unavailable: '+str(exc))
        if getattr(exc,'response',None) is not None:st.code(exc.response.text)
