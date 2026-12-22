from workspace_help import hint
"""Reference-based cell type suggestions and explicit manual review."""
import io
import json
import requests
import pandas as pd
import altair as alt
import streamlit as st

def call(url,payload=None,params=None,raw=False):
    r=requests.get(url,params=params,timeout=60) if payload is None else requests.post(url,json=payload,timeout=60)
    r.raise_for_status()
    if raw:
        if len(r.content)>64*1024*1024:raise ValueError('Oversized annotation artifact')
        return r.content
    return r.json()

def read(data):
    return pd.read_csv(io.BytesIO(data),sep='\t',dtype=str,keep_default_na=False)

def panel(api,rid,key,cells):
    key+='v210_'
    base=f'{api}/api/dynamic/results/{rid}/annotation'
    st.subheader('Reference-based cell type annotation')
    hint('Cell annotation')
    st.caption('Cluster-level positive marker overlap. Scores are heuristic support fractions, not calibrated confidence. Labels are not clinical or independently validated cell types.')
    try:
        state=call(base)
        if state.get('status')=='completed':
            jid=state['job_id'];review_id=state.get('review_id')
            jobkey=key+jid+'_'+str(review_id)
            if jobkey not in st.session_state:
                params={'job_id':jid}
                if review_id:params['review_id']=review_id
                st.session_state[jobkey]={n:call(base+'/file/'+n,params=params,raw=True) for n in state['files']}
            data=st.session_state[jobkey]
            summary=read(data['cluster_annotations.tsv'])
            shown=summary.copy()
            for c in ('support_fraction','runner_up_fraction','margin'):shown[c]=pd.to_numeric(shown[c]).round(3)
            st.dataframe(shown,hide_index=True,use_container_width=True)
            a,b=st.columns(2);a.metric('Suggested clusters',int((summary.suggested_cell_type!='Unassigned').sum()));b.metric('Unassigned clusters',int((summary.suggested_cell_type=='Unassigned').sum()))
            label='reviewed_cell_type' if review_id else 'suggested_cell_type'
            assigned=read(data['reviewed_cells.tsv' if review_id else 'cell_annotations.tsv'])
            plot=cells.merge(assigned[['cell_id','cluster',label]],on=['cell_id','cluster'],validate='one_to_one')
            if len(plot)!=len(cells):raise ValueError('Annotation and cluster IDs disagree')
            if len(plot)>20000:plot=plot.sample(20000,random_state=0);st.caption('UMAP sampled to 20,000 cells; export is complete.')
            chart=alt.Chart(alt.Data(values=plot.to_dict('records'))).mark_circle(size=40,opacity=.8).encode(
                x=alt.X('umap1:Q',title='UMAP 1',scale=alt.Scale(zero=False)),y=alt.Y('umap2:Q',title='UMAP 2',scale=alt.Scale(zero=False)),
                color=alt.Color(label+':N',title='Reviewed label' if review_id else 'Suggested label'),
                tooltip=['cell_id:N','cluster:N',label+':N']).properties(height=450).interactive()
            st.altair_chart(chart,use_container_width=True)
            with st.expander('Candidate evidence and methods'):
                cluster=st.selectbox('Cluster',summary.cluster.tolist(),key=jobkey+'candidate')
                scores=read(data['candidate_scores.tsv'])
                st.dataframe(scores[scores.cluster==cluster],hide_index=True,use_container_width=True)
                st.json(json.loads(data['methods.json']))
            with st.expander('Review and edit cluster labels',expanded=not review_id):
                if review_id:
                    st.caption('Previously saved review')
                    st.json(json.loads(data['review.json']))
                prior=read(data['reviewed_clusters.tsv']) if review_id else summary
                ed=prior[['cluster','reviewed_cell_type' if review_id else 'suggested_cell_type']].rename(columns={'reviewed_cell_type' if review_id else 'suggested_cell_type':'cell_type'})
                st.caption('Edit labels or set Unassigned. All cluster-level labels are propagated to cells. Review does not prove identity.')
                with st.form(jobkey+'review'):
                    edited=st.data_editor(ed,disabled=['cluster'],hide_index=True,use_container_width=True,key=jobkey+'editor')
                    reviewer=st.text_input('Reviewer')
                    note=st.text_area('Evidence and rationale (required)')
                    submit=st.form_submit_button('Save reviewed labels')
                if submit:
                    call(base+'/review',{'job_id':jid,'previous_review_id':review_id,'rows':edited.to_dict('records'),'reviewer':reviewer,'note':note})
                    st.rerun()
            for name,content in data.items():
                st.download_button('Download '+name,content,name,'text/plain',key=jobkey+'dl_'+name)
        with st.expander('Configure marker reference',expanded=state.get('status')!='completed'):
            marker=call(f'{api}/api/dynamic/results/{rid}/markers')
            if marker.get('status')!='completed':
                st.info('Complete Marker genes analysis first.');return
            st.caption('UTF-8 tab-separated file: cell_type and gene_id columns. At least two candidate types and two distinct positive markers per type. Use organism-, tissue- and identifier-matched evidence.')
            st.download_button('Download example format (placeholder identifiers)',b'cell_type\tgene_id\nType_A\tGENE_A\nType_A\tGENE_B\nType_B\tGENE_C\nType_B\tGENE_D\n','annotation_reference_template.tsv','text/plain',key=key+'template')
            ref=st.file_uploader('Reviewed marker reference',type=['tsv','txt'],key=key+'ref', help='Upload reviewed organism-matched markers using the exact gene identifier namespace.')
            source=st.text_input('Source, species, tissue, gene ID namespace and version',key=key+'source')
            approved=st.checkbox('I reviewed the reference and confirmed exact gene identifiers.',key=key+'approve')
            top=st.selectbox('Top positive marker rank limit',[20,50,100],index=1,key=key+'top')
            if st.button('Generate annotation suggestions',key=key+'run'):
                if ref is None or not 0<ref.size<=1024*1024:raise ValueError('Upload reference up to 1 MiB')
                call(base,{'reference':ref.getvalue().decode('utf-8-sig'),'source':source,'reviewed':approved,'top_markers':top})
                st.rerun()
    except (requests.RequestException,ValueError,KeyError,TypeError) as exc:
        st.error('Annotation unavailable: '+str(exc))
        if getattr(exc,'response',None) is not None:st.code(exc.response.text)
