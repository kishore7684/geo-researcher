"""Standalone GEO acquisition + reviewed count study setup, no LLM dependency."""
from pathlib import Path
from urllib.parse import quote
import re
import requests
import pandas as pd
import streamlit as st

def request(api,method,path,body=None,timeout=60):
    r=requests.request(method,api+'/api/dynamic'+path,json=body,timeout=timeout)
    if not r.ok:
        try: detail=r.json().get('detail',r.text)
        except ValueError: detail=r.text
        raise ValueError(f'HTTP {r.status_code}: {detail}')
    return r.json()

def wizard(api):
    st.divider()
    st.header('GEO input setup')
    st.caption('Discover public GEO files, inspect a count table, review the biological design and launch a standard workflow without an advisory LLM call.')
    accession=st.text_input('Accession for input setup',value='',placeholder='GSE99884',key='v25_accession', help='Enter the GEO series identifier to discover supplementary files.').strip().upper()
    if not re.fullmatch(r'GSE\d{1,12}',accession):
        return
    with st.expander('Discover & download GEO data',expanded=True):
        if st.button('Discover GEO files',key='v25_discover'):
            try:
                with st.spinner('Checking official GEO supplementary and matrix directories…'):
                    st.session_state['v25_discovery']=(accession,request(api,'GET',f'/geo/{accession}/files',timeout=90))
            except (requests.RequestException,ValueError) as e: st.error(str(e))
        discovery=st.session_state.get('v25_discovery')
        if discovery and discovery[0]==accession:
            info=discovery[1]
            for warning in info['warnings']: st.warning(warning)
            files=info['files']
            if not files: st.info('No supported processed tables listed. Use local inputs or download manually from GEO.')
            supp=[x for x in files if x['category']=='suppl']
            if supp:
                filename=st.selectbox('Processed supplementary file',[x['name'] for x in supp],key='v25_file_'+accession)
                st.caption('File type is not proof of raw counts. Downloads capped at 128 MiB; archives and sequencing reads are excluded.')
                if st.button('Download selected file',key='v25_download'):
                    try:
                        with st.spinner('Downloading from official GEO…'):
                            data=request(api,'POST','/geo/download',{'accession':accession,'category':'suppl','name':filename},timeout=210)
                        st.session_state['v25_downloaded']=(accession,data['directory'])
                        st.session_state['v25_dir_'+accession]=data['directory']
                        st.success(f"Downloaded {data['file']} ({data['bytes']:,} bytes)")
                    except (requests.RequestException,ValueError) as e: st.error(str(e))
            matrix=[x['name'] for x in files if x['category']=='matrix' and x['name'].endswith('series_matrix.txt.gz')]
            if matrix:
                name=st.selectbox('GEO sample metadata source',matrix,key='v25_matrix_'+accession)
                if st.button('Read GEO sample descriptions',key='v25_read_matrix'):
                    try:
                        with st.spinner('Reading sample header only…'):
                            data=request(api,'GET',f'/geo/{accession}/samples/{quote(name,safe="")}',timeout=120)
                            st.session_state['v25_samples']=(accession,name,data['samples'])
                    except (requests.RequestException,ValueError) as e: st.error(str(e))
    sample_data=st.session_state.get('v25_samples')
    samples=sample_data[2] if sample_data and sample_data[0]==accession else []
    if samples:
        with st.expander('GEO sample evidence',expanded=False):
            st.dataframe(pd.DataFrame(samples).assign(characteristics=lambda d:d.characteristics.map(lambda v:'; '.join(v))),hide_index=True,use_container_width=True)
            st.caption('GEO sample accessions and titles are evidence, not proof of independent cultures or patients.')
    project=Path(__file__).resolve().parents[1]
    downloaded=st.session_state.get('v25_downloaded')
    default=str(project/'data'/'geo'/accession)
    path=st.text_input('Local input directory for review',value=default,key='v25_dir_'+accession)
    if downloaded and downloaded[0]==accession:
        st.info('Downloaded files are stored in: '+downloaded[1]+' — you can select or edit the input directory below.')
    key=(accession,path)
    if st.button('Inspect local input tables',key='v25_inspect'):
        try:
            with st.spinner('Inspecting local table structure…'):
                data=request(api,'POST','/inputs/inspect',{'accession':accession,'input_dir':path},timeout=120)
                st.session_state['v25_inspection']=(key,data)
                st.session_state.pop('v25_reviewed',None)
        except (requests.RequestException,ValueError) as e: st.error(str(e))
    inspection=st.session_state.get('v25_inspection')
    if not inspection or inspection[0]!=key:return
    data=inspection[1]
    tables=[t for t in data['tables'] if t['complete'] and len(t['integer_columns'])>=4]
    if not tables:
        st.warning('No completely profiled table with four integer-compatible columns. Use a custom workflow or a smaller/reformatted source.')
        return
    idx=st.selectbox('Count table',range(len(tables)),format_func=lambda i:f"{tables[i]['file']} / {tables[i]['sheet']} ({tables[i]['rows']:,} rows)",key='v25_table', help='Choose the inspected raw-count worksheet, not normalized values.')
    t=tables[idx]
    widget_id=__import__('hashlib').sha256(repr((key,t['file'],t['sheet'])).encode()).hexdigest()[:12]
    genes=t['columns']; id_options=[x for x in genes if re.fullmatch(r'(?i)(gene|feature|probe|transcript)[._ -]?(id|ids|identifier|identifiers)?|id',x)]
    gene=st.selectbox('Gene identifier column',genes,index=genes.index(id_options[0]) if id_options else 0,key='v25_gene_'+widget_id, help='Exact unique feature identifier column; do not infer gene labels from row order.')
    options=[c for c in t['integer_columns'] if c!=gene]
    raw=[c for c in t['raw_labeled'] if c in options]
    chosen=st.multiselect('Sample count columns',options,default=raw,key='v25_cols_'+widget_id, help='Select verified raw integer columns matching reviewed sample IDs.')
    st.caption('Integer-compatible is only a numerical property. Select only study-documented unnormalized gene-level counts.')
    if len(chosen)<4:return
    suggested=[]
    for col in chosen:
        hit=[s for s in samples if col in (s['gsm'],s['title'])]
        suggested.append({'sample_id':col,'GEO accession':hit[0]['gsm'] if len(hit)==1 else '',
                          'GEO title':hit[0]['title'] if len(hit)==1 else '',
                          'GEO characteristics':'; '.join(hit[0]['characteristics']) if len(hit)==1 else 'Manual mapping required'})
    if samples:
        st.dataframe(pd.DataFrame(suggested),hide_index=True,use_container_width=True)
    saved={r['sample_id']:r for r in data['existing_metadata']}
    initial=pd.DataFrame([{'sample_id':c,'condition':saved.get(c,{}).get('condition',''),
                           'biological_unit':saved.get(c,{}).get('biological_unit','')} for c in chosen])
    edit_id=__import__('hashlib').sha256(repr((widget_id,gene,chosen)).encode()).hexdigest()[:12]
    st.subheader('Review sample design')
    st.caption('Use study records to enter conditions and unique biological units. Do not infer independence from replicate labels. This route is for simple independent groups, not paired or batch-adjusted designs.')
    edited=st.data_editor(initial,disabled=['sample_id'],num_rows='fixed',hide_index=True,use_container_width=True,key='v25_editor_'+edit_id)
    note=st.text_area('Study evidence for count provenance and design (GEO/paper details)',key='v25_note_'+edit_id)
    confirm=st.checkbox('I reviewed raw counts, sample mapping, biological independence and suitability of a condition-only model',key='v25_confirm_'+edit_id)
    overwrite=False
    if data['metadata_exists'] or data['selection_exists']:
        overwrite=st.checkbox('Replace existing reviewed metadata/selection (backups retained)',key='v25_overwrite_'+edit_id)
    if st.button('Save reviewed design',key='v25_save_'+edit_id):
        try:
            selection={'file':t['file'],'sheet':t['sheet'],'id':gene,'columns':chosen,'raw_counts_reviewed':confirm}
            result=request(api,'POST','/inputs/review',{'accession':accession,'input_dir':path,'selection':selection,
                      'rows':edited.fillna('').astype(str).to_dict('records'),'confirmed':confirm,'overwrite':overwrite,'evidence_note':note},timeout=120)
            st.session_state['v25_reviewed']=(key,edit_id,result,edited.fillna('').astype(str).to_dict('records'))
            data['metadata_exists']=True; data['selection_exists']=True
            st.success('Reviewed selection and sample_metadata.tsv saved.')
        except (requests.RequestException,ValueError) as e:st.error(str(e))
    review=st.session_state.get('v25_reviewed')
    if not review or review[:2]!=(key,edit_id):return
    if edited.fillna('').astype(str).to_dict('records')!=review[3]:
        st.warning('Design edited since last save; save the new review before execution.')
        return
    groups=review[2]['conditions']
    a,b=st.columns(2)
    treatment=a.selectbox('Treatment',groups,index=1,key='v25_treatment_'+edit_id, help='The numerator or condition of interest in the contrast.')
    control=b.selectbox('Control',groups,index=0,key='v25_control_'+edit_id, help='The reference or denominator group in the contrast.')
    objective=f'DESeq2 verified two-group: {treatment} vs {control}'
    st.code(objective,language=None)
    if st.button('Execute reviewed DESeq2 workflow',key='v25_execute_'+edit_id,disabled=treatment==control):
        try:
            result=request(api,'POST','/execute',{'accession':accession,'objective':objective,'input_dir':path,
                    'metadata':{'accession':accession},'plan':{}},timeout=30)
            st.session_state['v25_run_id']=result['run_id']
            st.session_state['v2_run_id']=result['run_id']
        except (requests.RequestException,ValueError) as e:st.error(str(e))

def wizard_progress(api):
    rid=st.session_state.get('v25_run_id')
    if not rid:return
    @st.fragment(run_every='3s')
    def progress():
        try:
            run=request(api,'GET',f'/status/{rid}',timeout=10)
            st.write(f"Run {rid} · {run['status']}")
            st.progress(run['completed']/max(1,run['total']),text=run['stage'])
            if run.get('error'):st.warning(run['error'])
            for step in run.get('steps',[]):
                with st.expander(f"{step['stage']} · {step['status']} (attempt {step['attempt']})"):
                    if step.get('error'):st.error(step['error'])
                    if step.get('log_tail'):st.code(step['log_tail'],language=None)
            if run['status']=='executed_unvalidated':st.success('Execution completed. Open the run ID in Research results dashboard below.')
        except (requests.RequestException,ValueError) as e:st.warning(str(e))
    progress()
