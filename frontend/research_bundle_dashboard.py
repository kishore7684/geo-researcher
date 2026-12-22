from workspace_help import hint
"""Explicit local export of research artifacts, not a replay job."""
import re
import requests
import streamlit as st

FAMILIES={'Dynamic (bulk or single-cell)':'dynamic','DNA methylation':'methylation','ATAC / multiome':'multiome','Independent benchmark':'benchmark'}

def dashboard(api):
    st.divider()
    st.header('Reproducible research package')
    hint('Reproducible research package')
    st.caption('Download completed analysis artifacts, scripts, provenance and integrity hashes. No analysis is rerun.')
    with st.expander('Export research package'):
        family=FAMILIES[st.selectbox('Export type',list(FAMILIES),key='v217_family', help='Choose the completed execution or benchmark family to package.')]
        rid=st.text_input('Completed run or benchmark ID',value=st.session_state.get('v2_run_id',''),key='v217_run', help='Enter the exact 32-character ID from a previously saved execution of this type.').strip()
        inputs=st.checkbox('Include frozen original inputs / benchmark reference and candidate',key='v217_inputs', help='Include original snapshots in the archive. They may contain identifiers or sensitive data.')
        logs=st.checkbox('Include saved execution and dependency build logs',key='v217_logs', help='Add saved full logs to the export; state metadata may already contain log excerpts.')
        st.warning('Even without original inputs or full log files, scripts, state, derived count matrices and result tables may contain sensitive identifiers, local paths or confidential metadata. Inspect before sharing. Archive is not encrypted.')
        confirmed=st.checkbox('I understand and authorize this local export.',key='v217_confirm')
        if st.button('Prepare reproducibility ZIP',disabled=not confirmed,key='v217_prepare', help='Collect successful scripts and artifacts with integrity hashes; does not rerun analysis.'):
            st.session_state.pop('v217_download',None)
            try:
                if not re.fullmatch('[a-f0-9]{32}',rid):raise ValueError('Enter a valid completed run ID.')
                with st.spinner('Hashing and compressing saved files…'):
                    with requests.post(f'{api}/api/dynamic/research-bundle',json=dict(family=family,run_id=rid,include_inputs=inputs,include_logs=logs,confirmed=confirmed),timeout=(10,240),stream=True) as resp:
                        if not resp.ok:raise ValueError(resp.text[:1000])
                        data=bytearray()
                        for block in resp.iter_content(1024*1024):
                            data.extend(block)
                            if len(data)>150*1024*1024:raise ValueError('Package exceeds 150 MiB.')
                    st.session_state['v217_download']=((family,rid,inputs,logs),bytes(data))
            except (ValueError,requests.RequestException) as exc:st.error(str(exc))
        saved=st.session_state.get('v217_download')
        if saved and confirmed and saved[0]==(family,rid,inputs,logs):
            st.download_button('Download research ZIP',saved[1],file_name=f'GEO_bundle_{rid}.zip',mime='application/zip',key='v217_save')
            if st.button('Clear prepared ZIP from session',key='v217_clear'):
                st.session_state.pop('v217_download',None);st.rerun()
        st.caption('Core analysis only; later single-cell extension jobs and Docker images are not included. Export limits: 768 MiB source files, 150 MiB compressed archive, 400 entries.')
