from workspace_help import hint
"""Report downloads; HTML can be opened offline and printed to PDF."""
import re
import requests
import streamlit as st

def dashboard(api):
    st.header('Scientific report generator')
    hint('Scientific report generator')
    st.caption('Download an offline, printable report from saved results. No LLM interpretation or scientific validation is implied.')
    key='v215_'
    with st.expander('Generate a report',expanded=False):
        family=st.radio('Execution type',['dynamic','methylation','multiome'],format_func=lambda x:{'dynamic':'RNA-seq / single-cell / dynamic execution','methylation':'DNA methylation','multiome':'scATAC / paired multiome'}[x],key=key+'family', help='Choose the completed execution family to report.')
        latest={'dynamic':st.session_state.get('v2_run_id',''),'methylation':st.session_state.get('v213_rid',''),'multiome':st.session_state.get('v214_rid','')}
        rid=st.text_input('Completed run ID',value=latest[family] or '',key=key+'id_'+family, help='Enter the exact 32-character ID from a previously saved execution of this type.').strip()
        extensions=st.checkbox('Include latest completed single-cell extensions',value=True,disabled=family!='dynamic',key=key+'extensions')
        cache=key+'report'
        if st.button('Generate scientific report',key=key+'generate', help='Create printable HTML of recorded analysis methods, output and caveats.'):
            if not re.fullmatch('[a-f0-9]{32}',rid):st.error('Enter a valid 32-character completed run ID')
            else:
                st.session_state.pop(cache,None)
                try:
                    with st.spinner('Reading saved results and building report…'):
                        r=requests.post(api+'/api/dynamic/scientific-report',json={'family':family,'run_id':rid,'include_extensions':extensions},timeout=180)
                        r.raise_for_status()
                        if len(r.content)>24*1024*1024:raise ValueError('Report exceeds size limit')
                        st.session_state[cache]=(family,rid,extensions,r.content)
                except (requests.RequestException,ValueError) as exc:
                    st.error(str(exc))
                    if getattr(exc,'response',None) is not None:st.code(exc.response.text)
        cached=st.session_state.get(cache)
        if cached and cached[:3]==(family,rid,extensions):
            st.success('Report prepared from saved artifacts.')
            st.download_button('Download scientific report (HTML)',cached[3],f'GEO_report_{rid}.html','text/html',key=key+'download')
            st.caption('Open the downloaded HTML in a browser. Use Ctrl+P → Save as PDF. Embedded figures work offline; full tables stay in the original run.')
