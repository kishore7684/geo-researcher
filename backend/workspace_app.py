"""Separate authenticated local API. Do not mount unrestricted legacy routers."""
import subprocess
from contextlib import asynccontextmanager
from fastapi import FastAPI, Request, Depends, HTTPException
from fastapi.responses import JSONResponse, Response, FileResponse
from pydantic import BaseModel, Field
from backend.services.workspace_store import Store, MAX_UPLOAD, RESOURCE, TERMINAL
from backend.services.workspace_queue import Queue
from backend.services.execution_state import read_state
from backend.services import research_bundle, dependency_manager, workspace_count_review as count_review
from backend.services import workspace_objective
from backend.services.remote_import import ImportManager

@asynccontextmanager
async def lifespan(app):
    app.state.store=Store();app.state.queue=Queue(app.state.store);app.state.queue.start()
    try:
        app.state.remote_imports=ImportManager(app.state.store)
        try:yield
        finally:app.state.remote_imports.shutdown()
    finally:app.state.queue.shutdown()

app=FastAPI(title='GEO Researcher local workspace',version='2.23.1',lifespan=lifespan,docs_url=None,redoc_url=None,openapi_url=None)
@app.middleware('http')
async def local(request,call_next):
    if request.client is None or request.client.host not in ('127.0.0.1','::1') or request.headers.get('origin') or request.headers.get('sec-fetch-site'):
        return JSONResponse({'detail':'Local server-to-server requests only'},403)
    length=request.headers.get('content-length')
    if length is None and request.method in ('POST','PUT'):return JSONResponse({'detail':'Content-Length required'},411)
    if length is not None:
        try:
            if int(length)<0 or int(length)>(MAX_UPLOAD if request.method=='PUT' else 64*1024):return JSONResponse({'detail':'Request exceeds size limit'},413)
        except ValueError:return JSONResponse({'detail':'Invalid request length'},400)
    response=await call_next(request);response.headers['Cache-Control']='no-store';response.headers['X-Content-Type-Options']='nosniff'
    return response
@app.exception_handler(ValueError)
async def invalid(_,exc):return JSONResponse({'detail':str(exc)},400)
@app.exception_handler(FileNotFoundError)
async def missing(_,exc):return JSONResponse({'detail':'Not found'},404)
@app.exception_handler(PermissionError)
async def denied(_,exc):return JSONResponse({'detail':str(exc)},401)

def store(request:Request):return request.app.state.store
def token(request:Request):
    raw=request.headers.get('authorization','')
    if not raw.startswith('Bearer '):raise HTTPException(401,'Sign in required')
    return raw[7:]
def user(request:Request):return store(request).auth(token(request))
class Credentials(BaseModel):
    username:str=Field(max_length=32)
    password:str=Field(max_length=128)
class Register(Credentials):
    invite:str=Field(max_length=256)
class Project(BaseModel):
    title:str=Field(min_length=1,max_length=120)
    accession:str=Field(default="",max_length=32)
    objective:str=Field(min_length=1,max_length=4000)
class Update(BaseModel):
    accession:str|None=Field(default=None,max_length=32)
    title:str=Field(min_length=1,max_length=120)
    objective:str=Field(min_length=1,max_length=4000)
class Submit(BaseModel):
    profiles:list[str]=Field(default_factory=list,max_length=8)
    resource:str='standard'
    rate:float=Field(default=0,ge=0,le=1000)
    previous:str|None=None
class Export(BaseModel):
    include_inputs:bool=False
    include_logs:bool=False
    confirmed:bool=False

@app.get('/health')
def health(request:Request):return {'status':'running','mode':'authenticated local workspace','version':app.version,'queue':request.app.state.queue.health}
@app.post('/register')
def register(data:Register,s:Store=Depends(store)):
    s.register(data.username,data.password,data.invite);return {'registered':True}
@app.post('/login')
def login(data:Credentials,s:Store=Depends(store)):return s.login(data.username,data.password)
@app.post('/logout')
def logout(t:str=Depends(token),owner:str=Depends(user),s:Store=Depends(store)):
    s.logout(t);return {'logged_out':True}
@app.get('/projects')
def projects(owner:str=Depends(user),s:Store=Depends(store)):return [dict(p,objective_route=workspace_objective.route(p["objective"])) for p in s.projects(owner)]
@app.post('/projects')
def create(data:Project,owner:str=Depends(user),s:Store=Depends(store)):return s.create_project(owner,data.title,data.accession,data.objective)
@app.put('/projects/{pid}')
def update(pid:str,data:Update,owner:str=Depends(user),s:Store=Depends(store)):return s.update_project(owner,pid,data.title,data.objective,data.accession)
@app.get('/projects/{pid}/inputs')
def inputs(pid:str,owner:str=Depends(user),s:Store=Depends(store)):return s.inputs(owner,pid)
@app.put('/projects/{pid}/inputs/{name}')
async def upload(pid:str,name:str,request:Request,owner:str=Depends(user),s:Store=Depends(store)):
    s.project(owner,pid);data=bytearray()
    async for part in request.stream():
        data.extend(part)
        if len(data)>MAX_UPLOAD:raise HTTPException(413,'Input exceeds 32 MiB')
    from starlette.concurrency import run_in_threadpool
    return await run_in_threadpool(s.upload,owner,pid,name,bytes(data))
@app.delete('/projects/{pid}/inputs/{name}')
def delete_input(pid:str,name:str,owner:str=Depends(user),s:Store=Depends(store)):
    s.delete_input(owner,pid,name);return {'deleted':True}

class RemoteInput(BaseModel):
    url:str=Field(min_length=1,max_length=2048)
    name:str=Field(default="",max_length=160)

def imports(request:Request):
    return request.app.state.remote_imports

@app.get('/projects/{pid}/imports')
def list_imports(pid:str,owner:str=Depends(user),manager:ImportManager=Depends(imports)):
    return manager.list(owner,pid)

@app.post('/projects/{pid}/imports',status_code=202)
def start_import(pid:str,data:RemoteInput,owner:str=Depends(user),manager:ImportManager=Depends(imports)):
    return manager.start(owner,pid,data.url,data.name)

@app.post('/projects/{pid}/imports/{iid}/cancel')
def cancel_import(pid:str,iid:str,owner:str=Depends(user),manager:ImportManager=Depends(imports)):
    return manager.cancel(owner,pid,iid)

@app.post('/projects/{pid}/jobs',status_code=202)
def submit(pid:str,data:Submit,owner:str=Depends(user),s:Store=Depends(store)):return workspace_objective.submit(s,owner,pid,data.profiles,data.resource,data.rate,data.previous)
@app.get('/jobs')
def jobs(pid:str|None=None,owner:str=Depends(user),s:Store=Depends(store)):
    if pid:s.project(owner,pid)
    return s.list_jobs(owner,pid)
@app.get('/jobs/{jid}')
def job(jid:str,owner:str=Depends(user),s:Store=Depends(store)):
    j=s.job(owner,jid)
    j["objective_route"]=workspace_objective.route(j["objective"])
    p=s.job_dir(j)/'run'/'state.json'
    if p.is_file():
        try:
            from backend.services.research_bundle import safe_path
            safe_path(s.job_dir(j),'run/state.json');j['execution']=read_state(p.parent)
        except (ValueError,OSError):j['execution']={'status':'unavailable'}
    return j
@app.post('/jobs/{jid}/cancel')
def cancel(jid:str,owner:str=Depends(user),s:Store=Depends(store)):return s.cancel(owner,jid)
@app.delete('/jobs/{jid}')
def delete_job(jid:str,owner:str=Depends(user),s:Store=Depends(store)):
    j=s.job(owner,jid)
    if j['status']=='interrupted':
        from backend.services.workspace_queue import cleanup
        try:cleanup(jid)
        except (OSError,RuntimeError,subprocess.TimeoutExpired):raise HTTPException(409,'Cannot verify interrupted container cleanup; start Docker and retry')
    s.delete_job(owner,jid);return {'deleted':True}
@app.get('/jobs/{jid}/file/{stage}/{name}')
def artifact(jid:str,stage:str,name:str,owner:str=Depends(user),s:Store=Depends(store)):
    j=s.job(owner,jid)
    if j['status']!='executed_unvalidated':raise HTTPException(409,'Only successful job artifacts can be downloaded')
    root=s.job_dir(j)/'run'
    research_bundle.safe_path(root,'state.json');state=read_state(root)
    if not any(step.get('stage')==stage and step.get('status')=='passed_execution' and name in [a['name'] for a in step.get('artifacts',[])] for step in state.get('steps',[])):
        raise HTTPException(404,'Artifact not found')
    p,_=research_bundle.safe_path(root,'previous/'+stage+'/'+name)
    if p.stat().st_size>64*1024*1024:raise HTTPException(413,'Artifact too large; use research bundle')
    return FileResponse(p,filename=name,media_type='application/octet-stream')
@app.post('/jobs/{jid}/bundle')
def bundle(jid:str,data:Export,owner:str=Depends(user),s:Store=Depends(store)):
    if not data.confirmed:raise ValueError('Confirm sensitive research data export')
    with s.lock:
        j=s.job(owner,jid)
        if j['status']!='executed_unvalidated':raise HTTPException(409,'Only completed jobs can be exported')
        root=s.job_dir(j)/'run';research_bundle.safe_path(root,'state.json')
        content=research_bundle.build(root,read_state(root),'dynamic',data.include_inputs,data.include_logs)
        return Response(content=content,media_type='application/zip',headers={'Content-Disposition':f'attachment; filename="GEO_bundle_{jid}.zip"'})
@app.get('/resources')
def resources(owner:str=Depends(user),s:Store=Depends(store)):
    return {'profiles':{k:{'cpus':v[0],'memory_gb':v[1],'stage_seconds':v[2],'wall_seconds':v[3]} for k,v in RESOURCE.items()},'dependencies':dependency_manager.catalog(),'usage':s.usage(owner)}

class CountSelection(BaseModel):
    file:str=Field(max_length=160)
    sheet:str=Field(max_length=160)
    id:str=Field(max_length=160)
    columns:list[str]=Field(min_length=4,max_length=256)
    raw_counts_reviewed:bool=False
class SampleRow(BaseModel):
    sample_id:str=Field(max_length=160)
    condition:str=Field(max_length=160)
    biological_unit:str=Field(max_length=160)
class CountReview(BaseModel):
    selection:CountSelection
    rows:list[SampleRow]=Field(min_length=4,max_length=256)
    confirmed:bool=False
    overwrite:bool=False
    evidence_note:str=Field(max_length=2000)
class ContrastJob(BaseModel):
    treatment:str=Field(max_length=160)
    control:str=Field(max_length=160)
    profiles:list[str]=Field(default_factory=list,max_length=8)
    resource:str='standard'
    rate:float=Field(default=0,ge=0,le=1000)

@app.get('/projects/{pid}/count-review')
def inspect_count_review(pid:str,owner:str=Depends(user),s:Store=Depends(store)):
    return count_review.inspect(s,owner,pid)
@app.post('/projects/{pid}/count-review')
def save_count_review(pid:str,data:CountReview,owner:str=Depends(user),s:Store=Depends(store)):
    return count_review.save(s,owner,pid,data.selection.model_dump(),[r.model_dump() for r in data.rows],data.confirmed,data.overwrite,data.evidence_note)
@app.post('/projects/{pid}/contrast-jobs',status_code=202)
def submit_contrast(pid:str,data:ContrastJob,owner:str=Depends(user),s:Store=Depends(store)):
    return count_review.queue(s,owner,pid,data.treatment,data.control,data.profiles,data.resource,data.rate)
