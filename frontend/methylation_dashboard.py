from workspace_help import hint
"""Independent local methylation run configuration and dashboard."""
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
    base=api+'/api/dynamic/methylation'
    st.header('DNA methylation analysis')
    hint('DNA methylation analysis')
    st.caption('Reviewed processed beta matrices · Independent two-group limma workflow · Research use only')
    key='v213_'
    try:
        with st.expander('Configure a methylation run',expanded=False):
            st.warning('Use only documented processed beta values on [0,1]. No IDAT, raw intensity, M-value input, detection-p filtering, batch correction or tumor classification. Select a design with ≥3 independent biological units per group and no required covariates.')
            accession=st.text_input('GEO accession',placeholder='GSE90496',key=key+'accession', help='Enter the GEO series identifier. The file directory and study must match.')
            directory=st.text_input('Local input directory (inside accession folder)',key=key+'directory')
            matrix=st.text_input('Beta table filename',value='beta.tsv.gz',key=key+'matrix')
            meta=st.text_input('Reviewed metadata filename',value='sample_metadata.tsv',key=key+'meta')
            st.caption('Matrix: probe_id then exact sample IDs, one probe per row. Metadata: sample_id, condition, biological_unit (TSV).')
            st.download_button('Example metadata format',b'sample_id\tcondition\tbiological_unit\nSAMPLE_1\tGroup_A\tUNIT_1\nSAMPLE_2\tGroup_B\tUNIT_2\n','methylation_metadata_template.tsv','text/plain',key=key+'template')
            payload={'accession':accession,'input_dir':directory,'matrix':matrix,'metadata':meta}
            if st.button('Inspect sample alignment',key=key+'inspect'):
                st.session_state[key+'preview']=(payload,request(base+'/inspect',payload))
            cached=st.session_state.get(key+'preview')
            if cached and cached[0]==payload:
                info=cached[1]
                st.dataframe(pd.DataFrame(info['metadata'],columns=['sample_id','condition','biological_unit']),hide_index=True,use_container_width=True)
                st.write(info['groups'])
                groups=sorted(g for g,n in info['groups'].items() if n>=3)
                if len(groups)<2:st.warning('Need two groups with at least three samples each.')
                else:
                    treatment=st.selectbox('Treatment / target group',groups,index=None,key=key+'treatment', help='The condition being compared; effect direction is treatment minus control.')
                    control=st.selectbox('Control / reference group',groups,index=None,key=key+'control', help='The baseline condition; effect direction is treatment minus control.')
                    provenance=st.text_area('Platform, upstream normalization/QC, design and source evidence',key=key+'provenance')
                    confirmed=st.checkbox('I reviewed beta units, upstream QC, sample independence and suitability of an unadjusted two-group model.',key=key+'confirmed')
                    if st.button('Run methylation workflow offline',key=key+'start'):
                        if not treatment or not control or treatment==control or not confirmed:raise ValueError('Choose two different groups and review design')
                        state=request(base+'/execute',dict(payload,treatment=treatment,control=control,provenance=provenance,confirmed=confirmed))
                        st.session_state[key+'rid']=state['run_id'];st.session_state[key+'open']=state['run_id'];st.rerun()
        rid=st.text_input('Methylation run ID',value=st.session_state.get(key+'rid',''),key=key+'open', help='Enter the exact 32-character ID from a previously saved execution of this type.')
        # button also refreshes via rerun; persist loaded ID across unrelated widgets.
        if st.button('Load / refresh methylation run',key=key+'load', help='Read saved progress and artifacts without launching a new analysis.'):
            st.session_state[key+'rid']=rid.strip()
        selected=st.session_state.get(key+'rid')
        if not selected or selected!=rid.strip():return
        if not re.fullmatch(r'[a-f0-9]{32}',selected):raise ValueError('Invalid methylation run ID')
        state=request(base+'/'+selected)
        st.write(f"{selected} · {state['status']} · {state['stage']}")
        if state.get('error'):st.error(state['error'])
        for step in state.get('steps',[]):
            with st.expander(step['stage']+' · exit '+str(step['exit_code'])):st.code(step['tail'])
        if state['status']!='completed':return
        cache=key+'artifacts_'+selected
        if cache not in st.session_state:st.session_state[cache]={name:request(base+'/'+selected+'/file/'+name,raw=True) for name in state['files']}
        data=st.session_state[cache];qc=json.loads(data['qc.json'])
        result=pd.read_csv(io.BytesIO(data['differential_methylation.tsv.gz']),sep='\t',compression='gzip',dtype={'probe_id':str})
        fdr=st.selectbox('FDR display threshold',[.01,.05,.1],index=1,key=key+'fdr', help='Filter differential results by adjusted p-value; this is a display setting, not a new model.')
        delta=st.slider('Minimum absolute delta beta',0.,1.,.1,.01,key=key+'delta', help='Absolute methylation fraction difference; 0.1 means ten percentage points.')
        sig=(result.p_adjusted<fdr)&(result.delta_beta.abs()>=delta)
        a,b,c=st.columns(3);a.metric('Tested CpGs / probes',len(result));b.metric('Hypermethylated',int((sig&(result.delta_beta>0)).sum()));c.metric('Hypomethylated',int((sig&(result.delta_beta<0)).sum()))
        st.caption('Delta beta = target minus control; tests use M-values. Filters change display, not inference.')
        st.success('Numerical audit passed; scientific validation and confounding assessment remain necessary.')
        sample=result.assign(selected=sig).sort_values('p_adjusted').head(25000).copy()
        sample['minus_log10_fdr']=-np.log10(np.maximum(sample.p_adjusted,1e-300))
        plot=alt.Chart(alt.Data(values=sample[['probe_id','delta_beta','minus_log10_fdr','selected']].to_dict('records'))).mark_circle(size=25,opacity=.7).encode(x=alt.X('delta_beta:Q',title='Delta beta'),y=alt.Y('minus_log10_fdr:Q',title='-log10 BH adjusted p'),color='selected:N',tooltip=['probe_id:N','delta_beta:Q','minus_log10_fdr:Q']).properties(height=400).interactive()
        st.altair_chart(plot,use_container_width=True)
        if len(result)>25000:st.caption('Interactive plot shows 25,000 lowest-FDR probes; static plot and full table include all probes.')
        st.dataframe(result.loc[sig].head(5000),hide_index=True,use_container_width=True)
        st.download_button('Download filtered probes',result.loc[sig].to_csv(sep='\t',index=False).encode(),'selected_methylation_probes.tsv','text/plain',key=key+'selected')
        st.image(data['pca.png']);st.image(data['heatmap.png'])
        with st.expander('QC, methods and provenance'):
            st.json(qc);st.json(state['configuration']);st.json(state['numerical_checks']);st.text(data['methods.txt'].decode('utf-8'))
        for name,content in data.items():st.download_button('Download '+name,content,name,'image/png' if name.endswith('.png') else 'application/gzip' if name.endswith('.gz') else 'text/plain',key=key+'dl_'+name)
    except (requests.RequestException,ValueError,KeyError,TypeError) as exc:
        st.error('Methylation workflow unavailable: '+str(exc))
        if getattr(exc,'response',None) is not None:st.code(exc.response.text)
