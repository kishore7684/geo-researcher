"""Authenticated local workspace UI. Run separately from the legacy research UI."""
import requests
import streamlit as st
from urllib.parse import quote
from workspace_help import hint,glossary
from workspace_count_review import wizard as review_wizard, contrast_controls
from workspace_remote_import import import_panel
API='http://127.0.0.1:8011'
st.set_page_config(page_title='GEO Researcher Workspace',layout='wide')
st.title('GEO Researcher')
st.caption('GEO and custom datasets • authenticated research workspace • v2.23.1')

def api(method,path,**kwargs):
    token=st.session_state.get('workspace_token')
    headers={'Authorization':'Bearer '+token} if token else {}
    r=requests.request(method,API+path,headers=headers,timeout=kwargs.pop('timeout',30),**kwargs)
    if not r.ok:
        if r.status_code==401 and token:
            st.session_state.clear()
        try:detail=r.json()['detail']
        except Exception:detail=r.text[:500]
        raise ValueError(str(detail))
    return r

def call(method,path,**kwargs):return api(method,path,**kwargs).json()
def refresh():st.rerun()
def sign_in():
    a,b=st.tabs(['Sign in','Create account'])
    with a:
        with st.form('login'):
            username=st.text_input('Username');password=st.text_input('Password',type='password')
            if st.form_submit_button('Sign in'):
                result=call('POST','/login',json={'username':username,'password':password})
                st.session_state.clear();st.session_state['workspace_token']=result['token'];st.session_state['workspace_username']=result['username'];refresh()
    with b:
        with st.form('register'):
            username=st.text_input('Choose username',help='3–32 letters, digits, dot, dash or underscore.')
            password=st.text_input('Choose password',type='password',help='At least 12 characters. Use a unique password.')
            invite=st.text_input('Local administrator invite',type='password')
            if st.form_submit_button('Create account'):
                call('POST','/register',json=dict(username=username,password=password,invite=invite));st.success('Account created. Sign in using the other tab.')
def profile_form(resources,key):
    options=resources['profiles'];profile=st.selectbox('Compute profile',list(options),index=1,key=key+'profile',help='Container CPU, RAM, per-stage timeout and best-effort total elapsed time limits.')
    config=options[profile];st.caption(f"{config['cpus']} vCPU • {config['memory_gb']} GiB RAM • {config['stage_seconds']//60} min per analysis container • {config['wall_seconds']//60} min wall budget")
    deps={d['id']:d['label'] for d in resources['dependencies']}
    profiles=st.multiselect('Approved optional packages',list(deps),format_func=lambda x:deps[x],key=key+'deps',help='Permit only trusted dependency recipes needed by this job. Scripts remain offline.')
    rate=st.number_input('Estimated hourly cost (your chosen currency)',min_value=0.,max_value=1000.,value=0.,step=.1,key=key+'rate',help='Optional planning rate for the selected machine. No actual payment, metering or cloud billing.')
    return dict(resource=profile,profiles=profiles,rate=rate)
def project_page(resources):
    hint('Projects')
    with st.expander('New project'):
        with st.form('project_create'):
            name=st.text_input('Project name');accession=st.text_input('GEO accession (optional)',placeholder='Leave blank for custom data',help='Enter a real GEO series ID only for a GEO study. Any supported local dataset can use an empty accession.')
            objective=st.text_area('Research objective',help='Start with Agent task: for a flexible Python/R workflow. Describe actual file formats, scientific design, desired outputs and limits. Reviewed DESeq2 contrasts still use the review wizard.')
            if st.form_submit_button('Create project'):
                p=call('POST','/projects',json=dict(title=name,accession=accession,objective=objective));st.session_state['project_select']=p['id'];refresh()
    projects=call('GET','/projects')
    if not projects:st.info('Create your first project to import or upload inputs and queue a job.');return
    mapping={p['id']:p for p in projects}
    pid=st.selectbox('Your research projects',list(mapping),format_func=lambda x:f"{mapping[x]['title']} · {mapping[x]['accession'] or 'Custom dataset'}",key='project_select')
    p=mapping[pid]
    st.subheader(p['title']);st.caption(p['accession'] or 'Custom dataset (no GEO accession)')
    with st.form('edit_'+pid):
        title=st.text_input('Project name',value=p['title']);accession=st.text_input('GEO accession (optional)',value=p['accession'],help='Clear to use a custom dataset. Existing jobs retain their original accession.');objective=st.text_area('Research objective',value=p['objective'])
        if st.form_submit_button('Save changes'):
            call('PUT','/projects/'+pid,json=dict(title=title,objective=objective,accession=accession));refresh()
    st.subheader('Processed input files')
    st.caption('Import a public dataset by link or upload local/private research files. Total project allowance: 128 MiB. Existing files are not overwritten.')
    import_panel(pid,call,refresh)
    st.markdown('**Upload local or private files**')
    st.caption('Maximum 32 MiB per uploaded file. You can also upload reviewed sample_metadata.tsv and reviewed_count_selection.json here.')
    uploads=st.file_uploader('Add files',accept_multiple_files=True,key='upload_'+pid,help='Only supported data formats, no executable scripts or arbitrary filesystem locations.')
    if st.button('Upload selected files',key='add_'+pid,disabled=not uploads):
        st.session_state.pop('count_review_'+pid,None)
        for f in uploads:api('PUT','/projects/'+pid+'/inputs/'+quote(f.name,safe=''),data=f.getvalue(),timeout=60)
        refresh()
    files=call('GET','/projects/'+pid+'/inputs')
    if files:
        st.dataframe(files,hide_index=True,use_container_width=True)
        name=st.selectbox('Input to remove',[f['name'] for f in files],key='remove_'+pid)
        if st.button('Remove selected input',key='remove_btn_'+pid,help='Removes this project input only; queued jobs preserve their frozen copies.'):
            call('DELETE','/projects/'+pid+'/inputs/'+quote(name,safe=''));st.session_state.pop('count_review_'+pid,None);refresh()
    route=p.get('objective_route',{})
    if route.get('blocked'):
        st.warning(route['message'])
        st.info('Use the count review below; after saving the design, select the treatment and control and click Queue reviewed contrast. Do not use Queue general objective for this request.')
    review=review_wizard(pid,p['accession'],call) if files else None
    cfg=profile_form(resources,'submit_'+pid)
    contrast_controls(pid,review,cfg,call)
    st.caption('General objective route uses the saved objective. Start it with Agent task: for a flexible multi-stage Python/R plan. All generated results still require review.')
    if st.button('Queue general objective',disabled=not files or route.get('blocked',False),help='Save a frozen copy of current inputs and objective, then run when the single worker is available.'):
        result=call('POST','/projects/'+pid+'/jobs',json=cfg,timeout=60);st.success('Queued '+result['id'])
def queue_page(resources):
    hint('Job queue')
    if st.button('Refresh queue',help='Read saved job and stage progress without rerunning the pipeline.'):refresh()
    jobs=call('GET','/jobs')
    if not jobs:st.info('No jobs yet.');return
    import pandas as pd
    st.dataframe(pd.DataFrame([dict(job=j['id'],dataset=j['accession'] or 'Custom dataset',status=j['status'],profile=j['resource'],submitted=pd.to_datetime(j['created'],unit='s')) for j in jobs]),hide_index=True,use_container_width=True)
    mapping={j['id']:j for j in jobs}
    jid=st.selectbox('Open job',list(mapping),format_func=lambda x:f"{mapping[x]['accession'] or 'Custom dataset'} · {mapping[x]['status']} · {x[:8]}")
    j=call('GET','/jobs/'+jid);state=j.get('execution',{})
    st.subheader(j['status']);st.write(j['objective'])
    if j.get('cancel') and j['status']=='running':st.warning('Cancellation requested. Waiting for safe checkpoint.')
    if state.get('total'):
        st.progress(min(1,state.get('completed',0)/state['total']),text=state.get('stage',''))
    if j.get('error'):st.warning(j['error'])
    route=j.get('objective_route',{})
    raw_label_error=bool(j.get('error') and ('raw-labeled' in j['error'].casefold() or 'raw-labelled' in j['error'].casefold()))
    if j['status']=='blocked' and (route.get('blocked') or raw_label_error):
        st.info('Open the project to review actual count columns and experimental design. A raw suffix is not required. Retrying frozen inputs will not add a review.')
        def open_review_project():
            st.session_state['workspace_page']='Projects'
            st.session_state['project_select']=j['project']
        st.button('Open project for count review',key='open_review_'+jid,on_click=open_review_project)

    if state.get('agent_plan'):
        with st.expander('LLM execution plan',expanded=True):
            for p in state['agent_plan']:
                st.write(f"{p['id']} · {p['title']} ({p['phase']})")
                st.caption(p['task']+' | Output: '+', '.join(p['outputs']))
    if state.get('agent_plan_attempts'):
        with st.expander('Planning attempts'):
            st.json(state['agent_plan_attempts'])
    for step in state.get('steps',[]):
        label=step.get('title') or step.get('stage')
        with st.expander(f"{label} · attempt {step.get('attempt','?')} · {step.get('status')}"):
            st.write(step.get('reason',''))
            if step.get('error'):st.error(step['error'])
            if step.get('error_category'):st.caption('Failure type: '+step['error_category'])
            if step.get('dependency_request'):
                d=step['dependency_request']
                st.warning(f"Missing {d['language']} import: {d['import']}. {d['note']}")
                if d.get('matching_profiles'):st.caption('Available profiles: '+', '.join(d['matching_profiles']))
            if step.get('required_dependency_profiles'):
                st.warning('Approve these profiles when queuing a new retry: '+', '.join(step['required_dependency_profiles']))
            if step.get('expected_outputs'):st.caption('Required artifacts: '+', '.join(step['expected_outputs']))
            if step.get('code_preview'):st.code(step['code_preview'],language='r' if step.get('language')=='r' else 'python')
            if step.get('log_tail'):st.code(step['log_tail'],language='text')
            if step.get('count_qc_check'):st.caption(step['count_qc_check'])
    if j['status'] in ('queued','running'):
        if st.button('Request cancellation',help='Queued jobs cancel immediately. Running Docker stages are stopped; LLM/dependency calls finish at checkpoint.'):
            call('POST','/jobs/'+jid+'/cancel',json={});refresh()
    else:
        with st.expander('Retry from frozen inputs'):
            route=j.get('objective_route',{})
            if route.get('blocked'):st.warning(route['message']+' Create a new reviewed contrast in Projects; retry preserves the old objective.')
            cfg=profile_form(resources,'retry_'+jid)
            if st.button('Queue new retry',disabled=route.get('blocked',False),help='Create a new job with the original objective and input hashes. Never resumes partially written stages.'):
                call('POST','/projects/'+j['project']+'/jobs',json=dict(cfg,previous=jid),timeout=60);refresh()
        if j['status']=='executed_unvalidated':
            artifacts=[(s['stage'],a['name']) for s in state.get('steps',[]) if s.get('status')=='passed_execution' for a in s.get('artifacts',[])]
            if artifacts:
                stage,name=st.selectbox('Result file',artifacts,format_func=lambda x:'/'.join(x),key='artifact_'+jid)
                if st.button('Prepare result download'):
                    r=api('GET',f'/jobs/{jid}/file/{quote(stage,safe="")}/{quote(name,safe="")}',timeout=90)
                    st.session_state['artifact_bytes']=(jid,stage,name,r.content)
                cached=st.session_state.get('artifact_bytes')
                if cached and cached[:3]==(jid,stage,name):st.download_button('Download result',cached[3],file_name=name)
            st.caption('Outputs and archives can contain sensitive data. Inspect before sharing.')
            inc=st.checkbox('Include original inputs',key='inc_'+jid);logs=st.checkbox('Include saved logs',key='logs_'+jid)
            agree=st.checkbox('Authorize research export',key='agree_'+jid)
            if st.button('Prepare research ZIP',disabled=not agree):
                r=api('POST','/jobs/'+jid+'/bundle',json=dict(include_inputs=inc,include_logs=logs,confirmed=True),timeout=240)
                st.session_state['job_zip']=(jid,inc,logs,r.content)
            zipdata=st.session_state.get('job_zip')
            if agree and zipdata and zipdata[:3]==(jid,inc,logs):st.download_button('Download research ZIP',zipdata[3],file_name=f'GEO_bundle_{jid}.zip')
        with st.expander('Delete terminal job'):
            confirmed=st.checkbox('Permanently delete this job, its outputs and frozen inputs',key='delete_'+jid)
            if st.button('Delete job',disabled=not confirmed):
                call('DELETE','/jobs/'+jid);st.session_state.pop('artifact_bytes',None);st.session_state.pop('job_zip',None);refresh()
def usage_page(resources):
    hint('Resource usage')
    u=resources['usage'];a,b,c=st.columns(3)
    a.metric('Stored data',f"{u['stored_bytes']/1024**2:.1f} MiB")
    b.metric('Allocated CPU-hours',f"{u['allocated_cpu_hours']:.3f}",help='Retained job elapsed hours multiplied by selected vCPU allocation. Includes waiting on model or dependencies.')
    c.metric('Estimated cost',f"{u['estimated_cost']:.3f}",help='Elapsed job hours multiplied by your chosen hourly rate. Not an invoice. Use one currency consistently.')
    st.progress(min(1,u['stored_bytes']/u['storage_limit_bytes']),text='Account storage allowance')
    st.write(f"{u['jobs']} retained jobs; {u['pending']} pending/running jobs.")
    st.dataframe([dict(profile=k,**v) for k,v in resources['profiles'].items()],hide_index=True)
    st.caption('Storage limit is checked at admission and execution checkpoints, not a hard filesystem quota. Cost history excludes deleted jobs. Docker image installs and Ollama memory are not included.')
try:
    if not st.session_state.get('workspace_token'):sign_in()
    else:
        st.sidebar.write('Signed in: **'+st.session_state['workspace_username']+'**')
        if st.sidebar.button('Sign out'):
            try:call('POST','/logout',json={})
            finally:st.session_state.clear()
            refresh()
        page=st.sidebar.radio('Workspace',['Projects','Job queue','Resource usage','Research help'],key='workspace_page',help='Navigate among saved datasets, asynchronous jobs, usage and tool explanations.')
        with st.sidebar.expander('Navigation help'):
            for label in ('Projects','Job queue','Resource usage'):hint(label)
        resources=call('GET','/resources')
        h=call('GET','/health');st.sidebar.caption('Queue: '+h['queue']+' · Backend '+h.get('version','older version'))
        if h.get('version')!='2.23.1':
            st.warning('Restart the updated workspace backend before submitting jobs.')
            st.stop()
        if page=='Projects':project_page(resources)
        elif page=='Job queue':queue_page(resources)
        elif page=='Resource usage':usage_page(resources)
        else:glossary()
except (ValueError,requests.RequestException) as e:
    st.error(str(e))
    if st.button('Refresh / return to sign-in'):refresh()
