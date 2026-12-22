from workspace_help import hint
"""Compare completed runs to an independently supplied, reviewed TSV."""
import re
import requests
import pandas as pd
import streamlit as st

TYPES={'Bulk RNA-seq / DESeq2':('dynamic','deseq2','gene_id\tlog2FoldChange\tpadj'),
       'Single-cell clustering':('dynamic','clusters','cell_id\tcluster'),
       'DNA methylation differential':('methylation','methylation','probe_id\tdelta_beta\tp_adjusted'),
       'ATAC / RNA–ATAC clustering':('multiome','clusters','cell_id\tcluster')}

def result(r):
    status=r['status']
    if status=='meets_reference_thresholds':st.success('Meets configured reference agreement thresholds; not scientific validation.')
    elif status=='inconclusive':st.warning('Inconclusive: too few comparable records or a degenerate partition.')
    else:st.error('Below configured reference agreement thresholds.')
    st.caption('Benchmark ID: '+r['benchmark_id']+' | Candidate run: '+r['run_id'])
    m=r['metrics']
    a,b,c=st.columns(3)
    a.metric('Matched IDs',m['matched_rows'])
    b.metric('Candidate coverage',f"{m['candidate_coverage']:.1%}")
    c.metric('Reference coverage',f"{m['reference_coverage']:.1%}")
    if r['kind']=='clusters':
        v=m['adjusted_rand_index'];st.metric('Adjusted Rand index','N/A' if v is None else f'{v:.4f}')
    else:
        v=m['joint_agreement_fraction'];st.metric('Within both effect and FDR tolerances','N/A' if v is None else f'{v:.1%}')
        if r.get('effect_sample'):
            st.caption('Matched finite effects (up to 1,000 deterministic sampled records).')
            st.scatter_chart(pd.DataFrame(r['effect_sample']),x='reference',y='candidate')
    st.dataframe(pd.DataFrame([{'Check':k,'Meets threshold':v} for k,v in r['checks'].items()]),hide_index=True)
    with st.expander('Metrics, thresholds and provenance'):
        st.json(m);st.json(r['thresholds'])
        st.write('Reference source:',r['source']);st.write('Analysis context:',r['context'])
        st.write('Candidate SHA-256:',r['candidate_sha256']);st.write('Reference SHA-256:',r['reference_sha256'])
        if r.get('identical_uncompressed_bytes'):st.warning('Candidate and reference bytes match exactly. Verify that the reference was independently produced, not copied.')
    st.caption(r['limitations'])

def dashboard(api):
    st.divider();st.header('Independent reference benchmark')
    hint('Independent reference benchmark')
    st.caption('Compare completed local results with a separately produced reference. No model calls, Docker jobs, or biological validation are performed.')
    with st.expander('Create benchmark'):
        label=st.selectbox('Result type',list(TYPES),key='v216_type', help='Choose result schema: differential expression, methylation or clustering.')
        family,kind,header=TYPES[label]
        rid=st.text_input('Candidate completed run ID',value=st.session_state.get('v2_run_id',''),key='v216_run', help='Enter the exact 32-character ID from a previously saved execution of this type.')
        modality=st.selectbox('Clustering modality',['atac','rna','integrated'],key='v216_mod', help='Select which saved embedding clustering is being compared.') if family=='multiome' else 'atac'
        st.caption('Required reference TSV header (exact identifiers and column names):')
        st.code(header,language='text')
        upload=st.file_uploader('Independent reference TSV',type=['tsv','txt'],key='v216_upload', help='Upload a separately produced comparable table with the required exact identifier columns.')
        source=st.text_input('Reference source (publication, independent script or repository/version)',key='v216_source',max_chars=1000)
        context=st.text_area('Matching cohort, preprocessing, contrast direction, units, method and versions (or clustering inputs)',key='v216_context',max_chars=4000)
        confirmed=st.checkbox('I reviewed the reference provenance and confirmed it was independently produced and comparable to the candidate.',key='v216_confirm')
        coverage=st.number_input('Minimum ID coverage in each table',.5,1.,.95,.01,key='v216_cov', help='Required fraction of exact IDs aligned in both candidate and reference.')
        if kind=='clusters':
            ari=st.number_input('Minimum adjusted Rand index',0.,1.,.9,.01,key='v216_ari', help='Threshold for agreement of cluster partitions independent of cluster label names.')
            agree,eff,fdr=.99,.01,.001
        else:
            agree=st.number_input('Minimum joint agreement fraction',.5,1.,.99,.01,key='v216_agree', help='Required fraction of comparable rows meeting both effect and adjusted p-value tolerances.')
            eff=st.number_input('Absolute effect tolerance',0.,10.,.01,.001,format='%.4f',key='v216_eff', help='Allowed absolute difference in effect sizes; use the same units and contrast direction.')
            fdr=st.number_input('Absolute adjusted p-value tolerance',0.,1.,.001,.001,format='%.4f',key='v216_fdr', help='Allowed absolute difference in adjusted p-values.')
            ari=.9
        st.caption('At least 10 comparable rows required. For differential results, finite coverage and missing-value agreement are also checked. Thresholds are user-defined, not universal scientific standards.')
        if st.button('Compare independent reference',key='v216_submit',disabled=not confirmed, help='Calculate reference agreement on exact matching IDs using configured tolerances, not biological validation.'):
            try:
                if not re.fullmatch('[a-f0-9]{32}',rid.strip()) or upload is None or not source.strip() or not context.strip():raise ValueError('Complete the run ID, reference file and provenance fields.')
                if upload.size>32*1024*1024:raise ValueError('Reference exceeds 32 MiB.')
                payload=dict(family=family,kind=kind,run_id=rid.strip(),modality=modality,reference=upload.getvalue().decode('utf-8'),source=source,context=context,confirmed=confirmed,min_coverage=coverage,min_agreement=agree,effect_atol=eff,fdr_atol=fdr,min_ari=ari)
                with st.spinner('Comparing reference records…'):
                    resp=requests.post(f'{api}/api/dynamic/benchmark',json=payload,timeout=180)
                    if not resp.ok:raise ValueError(resp.text[:1000])
                    st.session_state['v216_result']=resp.json()
                    st.session_state['v216_open']=resp.json()['benchmark_id']
            except (ValueError,requests.RequestException) as exc:st.error(str(exc))
    bid=st.text_input('Open saved benchmark ID',key='v216_open', help='Enter the exact 32-character ID from a previously saved execution of this type.')
    if st.button('Load benchmark',key='v216_load', help='Read saved progress and artifacts without launching a new analysis.'):
        try:
            if not re.fullmatch('[a-f0-9]{32}',bid.strip()):raise ValueError('Enter a valid benchmark ID.')
            resp=requests.get(f'{api}/api/dynamic/benchmark/{bid.strip()}',timeout=30)
            if not resp.ok:raise ValueError(resp.text[:1000])
            st.session_state['v216_result']=resp.json()
        except (ValueError,requests.RequestException) as exc:st.error(str(exc))
    r=st.session_state.get('v216_result')
    if not r or r['benchmark_id']!=bid.strip():return
    result(r)
    name=st.selectbox('Benchmark artifact',r['files'],key='v216_artifact')
    if st.button('Prepare artifact download',key='v216_prepare'):
        try:
            resp=requests.get(f"{api}/api/dynamic/benchmark/{r['benchmark_id']}/file/{name}",timeout=60);resp.raise_for_status()
            st.session_state['v216_download']=(r['benchmark_id'],name,resp.content)
        except requests.RequestException as exc:st.error(str(exc))
    d=st.session_state.get('v216_download')
    if d and d[:2]==(r['benchmark_id'],name):st.download_button('Download '+name,d[2],file_name=name,key='v216_download_button')
