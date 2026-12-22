"""Local-only v2 endpoints. Never expose to public networks."""
import os
from fastapi import APIRouter, HTTPException, Request as HTTPRequest, Depends
from pydantic import BaseModel, Field
from backend.services.dynamic_executor import start, status

def local_only(request: HTTPRequest):
    if os.getenv('ENABLE_LOCAL_DYNAMIC_EXECUTION') != '1':
        raise HTTPException(403,'Local experimental execution disabled')
    if request.client is None or request.client.host not in ('127.0.0.1','::1'):
        raise HTTPException(403,'Local requests only')
    if request.headers.get('origin') or request.headers.get('sec-fetch-site'):
        raise HTTPException(403,'Use the local Streamlit server or CLI, not a browser cross-origin request')

router=APIRouter(prefix='/api/dynamic',tags=['dynamic'],dependencies=[Depends(local_only)])
class Request(BaseModel):
    accession: str = Field(max_length=32)
    objective: str = Field(min_length=1,max_length=4000)
    input_dir: str = Field(default='',max_length=2048)
    metadata: dict = Field(default_factory=dict)
    plan: dict = Field(default_factory=dict)
    dependency_profiles: list[str] = Field(default_factory=list)

@router.post('/execute',status_code=202)
def run(request: Request):
    try:
        return start(request.accession.strip().upper(),request.objective,request.input_dir,request.metadata,request.plan,request.dependency_profiles)
    except RuntimeError as exc:
        raise HTTPException(409,str(exc))
    except (ValueError,OSError) as exc:
        raise HTTPException(400,str(exc))

@router.get('/status/{run_id}')
def get_status(run_id: str):
    try: return status(run_id)
    except FileNotFoundError: raise HTTPException(404,'Run not found')
    except ValueError as exc: raise HTTPException(400,str(exc))

# Only expose specific successful-stage products. Never accept a filesystem path.
from fastapi.responses import FileResponse
from backend.services.dynamic_executor import run_path
from backend.services.dataset_inspector import regular
from backend.services.numerical_audit import safe_audit
import json
from backend.services import single_cell_results as sc_results

RESULT_FILES = {
    'deseq2_results.tsv':'analysis', 'methods.txt':'analysis', 'session_info.txt':'analysis',
    'ma.png':'analysis','pca.png':'analysis','heatmap.png':'analysis','pca_scores.tsv':'analysis',
    'diagnostic_warnings.txt':'analysis','report.txt':'report','volcano.png':'report',
    'qc.json':'preprocess','sample_identifiers.tsv':'preprocess',
}

def completed_run(run_id):
    try:
        state=status(run_id)
        root=run_path(run_id)
        if state['status']!='executed_unvalidated':
            raise HTTPException(409,'Run is not successfully completed')
        return root,state
    except FileNotFoundError:
        raise HTTPException(404,'Run not found')
    except ValueError:
        raise HTTPException(400,'Invalid run ID')

def safe_product(root, stage, name):
    path=root/'previous'/stage/name
    # Reject directory links/reparse points and escaping resolved paths.
    for directory in (root,root/'previous',root/'previous'/stage):
        if not directory.is_dir() or directory.is_symlink() or getattr(directory.lstat(),'st_file_attributes',0)&0x400:
            return None
    if not path.is_file() or not regular(path) or not path.resolve().is_relative_to(root.resolve()):
        return None
    if path.stat().st_size>64*1024*1024:
        return None
    return path

@router.get('/results/{run_id}')
def get_results(run_id: str):
    root,state=completed_run(run_id)
    single=sc_results.is_reviewed(state)
    mapping=sc_results.SC_PRODUCTS if single else RESULT_FILES
    products=[name for name,stage in mapping.items() if safe_product(root,stage,name)]
    if single:
        return {'run_id':run_id,'accession':state['accession'],'objective':state.get('objective',''),
                'result_kind':'single_cell','files':[n for n in products if n!='analyzed.h5ad'],
                'large_files':[n for n in products if n=='analyzed.h5ad'],
                'numerical_audit':{'status':'not_applicable','reason':'DESeq2 audit does not apply.'},
                'scientific_validation':'not independently validated'}
    # Backward compatible with completed v2.3 runs; no mutation of prior runs.
    audit_path=root/'numerical_audit.json'
    if audit_path.is_file() and regular(audit_path):
        audit=json.loads(audit_path.read_text(encoding='utf-8'))
    else:
        audit=safe_audit(root,state.get('objective',''))
    return {'run_id':run_id,'accession':state['accession'],'objective':state.get('objective',''),
            'files':products,'numerical_audit':audit,'scientific_validation':'not independently validated'}

@router.get('/results/{run_id}/file/{name}')
def get_result_file(run_id: str, name: str):
    root,state=completed_run(run_id)
    mapping=sc_results.SC_PRODUCTS if sc_results.is_reviewed(state) else RESULT_FILES
    if name not in mapping: raise HTTPException(404,'Artifact not available')
    path=safe_product(root,mapping[name],name)
    if path is None: raise HTTPException(404,'Artifact not available')
    media='image/png' if name.endswith('.png') else 'application/octet-stream' if name.endswith('.h5ad') else 'text/plain; charset=utf-8'
    return FileResponse(path,media_type=media,filename=name)

# v2.5: discovery, acquisition and explicit review; inherits local-only dependency.
from backend.services import dynamic_executor as executor
from backend.services.geo_acquisition import discover, download, matrix_metadata
from backend.services.input_review import inspect, save_review, exact_matches

class InputRequest(BaseModel):
    accession: str = Field(max_length=32)
    input_dir: str = Field(default='',max_length=2048)

class DownloadRequest(BaseModel):
    accession: str = Field(max_length=32)
    category: str = Field(max_length=16)
    name: str = Field(max_length=200)

class ReviewRequest(InputRequest):
    selection: dict
    rows: list[dict]
    confirmed: bool = False
    overwrite: bool = False
    evidence_note: str = Field(default='',max_length=2000)

@router.get('/geo/{accession}/files')
def geo_files(accession: str):
    try: return discover(accession.upper())
    except (ValueError,OSError) as exc: raise HTTPException(400,str(exc))

@router.get('/geo/{accession}/samples/{name}')
def geo_samples(accession: str,name: str):
    try: return {'samples':matrix_metadata(accession.upper(),name)}
    except (ValueError,OSError) as exc: raise HTTPException(400,str(exc))

@router.post('/geo/download')
def geo_download(request: DownloadRequest):
    if not executor.LOCK.acquire(blocking=False): raise HTTPException(409,'Wait for active run or download')
    try: return download(executor.DATA_ROOT,request.accession.upper(),request.category,request.name)
    except (ValueError,OSError) as exc: raise HTTPException(400,str(exc))
    finally: executor.LOCK.release()

@router.post('/inputs/inspect')
def inspect_inputs(request: InputRequest):
    try: return inspect(executor.resolve_source(request.accession.upper(),request.input_dir))
    except (ValueError,OSError) as exc: raise HTTPException(400,str(exc))

@router.post('/inputs/review')
def review_inputs(request: ReviewRequest):
    if not executor.LOCK.acquire(blocking=False): raise HTTPException(409,'Wait for active run or download')
    try:
        source=executor.resolve_source(request.accession.upper(),request.input_dir)
        return save_review(source,request.selection,request.rows,request.confirmed,request.overwrite,request.evidence_note)
    except (ValueError,OSError,KeyError,TypeError) as exc: raise HTTPException(400,str(exc))
    finally: executor.LOCK.release()

from backend.services.dependency_manager import catalog

@router.get("/dependencies")
def dependency_catalog():
    return {"profiles":catalog()}

# v2.8: explicit offline marker characterization of reviewed successful single-cell runs only.
@router.post('/results/{run_id}/markers',status_code=202)
def start_marker_analysis(run_id: str):
    root,state=completed_run(run_id)
    try: return sc_results.start_markers(root,state)
    except RuntimeError as exc: raise HTTPException(409,str(exc))
    except (ValueError,OSError) as exc: raise HTTPException(400,str(exc))

@router.get('/results/{run_id}/markers')
def get_marker_status(run_id: str):
    root,state=completed_run(run_id)
    if not sc_results.is_reviewed(state): raise HTTPException(404,'Not a reviewed single-cell run')
    try: return sc_results.marker_status(root)
    except (ValueError,OSError) as exc: raise HTTPException(400,str(exc))

@router.get('/results/{run_id}/markers/file/{name}')
def get_marker_file(run_id: str,name: str):
    root,state=completed_run(run_id)
    if not sc_results.is_reviewed(state): raise HTTPException(404,'Not a reviewed single-cell run')
    try: path=sc_results.marker_product(root,sc_results.marker_status(root),name)
    except (ValueError,OSError) as exc: raise HTTPException(400,str(exc))
    if path is None: raise HTTPException(404,'Marker artifact unavailable')
    return FileResponse(path,media_type='image/png' if name.endswith('.png') else 'text/plain; charset=utf-8',filename=name)

# v2.9: user-supplied reference, explicit approval, offline trusted extensions.
from backend.services import network_enrichment_jobs as ne_jobs

class ExtensionRequest(BaseModel):
    reference: str = Field(min_length=1,max_length=4*1024*1024)
    source: str = Field(min_length=1,max_length=500)
    reviewed: bool = False
    approve_dependencies: bool = False
    tf_limit: int = 20
    target_limit: int = 10
    cluster: str = Field(default='',max_length=100)
    top_markers: int = 50

@router.post('/results/{run_id}/extensions/{kind}',status_code=202)
def start_extension(run_id: str,kind: str,request: ExtensionRequest):
    root,state=completed_run(run_id)
    try:return ne_jobs.start(root,state,kind,request.reference,request.source,request.reviewed,request.approve_dependencies,request.tf_limit,request.target_limit,request.cluster,request.top_markers)
    except RuntimeError as exc:raise HTTPException(409,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/results/{run_id}/extensions/{kind}')
def extension_status(run_id: str,kind: str):
    root,state=completed_run(run_id)
    if not sc_results.is_reviewed(state):raise HTTPException(404,'Not a reviewed single-cell run')
    try:return ne_jobs.status(root,kind)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/results/{run_id}/extensions/{kind}/file/{name}')
def extension_file(run_id: str,kind: str,name: str):
    root,state=completed_run(run_id)
    if not sc_results.is_reviewed(state):raise HTTPException(404,'Not a reviewed single-cell run')
    try:path=ne_jobs.product(root,kind,ne_jobs.status(root,kind),name)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))
    if path is None:raise HTTPException(404,'Extension artifact unavailable')
    return FileResponse(path,media_type='image/png' if name.endswith('.png') else 'text/plain; charset=utf-8',filename=name)

# v2.10: bounded marker-reference scoring and immutable manual review revisions.
from backend.services import cell_annotation as annotation

class AnnotationRequest(BaseModel):
    reference: str = Field(min_length=1,max_length=1024*1024)
    source: str = Field(min_length=1,max_length=1000)
    reviewed: bool = False
    top_markers: int = 50

class AnnotationRow(BaseModel):
    cluster: str = Field(min_length=1,max_length=160)
    cell_type: str = Field(min_length=1,max_length=160)

class AnnotationReview(BaseModel):
    job_id: str = Field(min_length=32,max_length=32)
    previous_review_id: str | None = Field(default=None,max_length=32)
    rows: list[AnnotationRow] = Field(max_length=100)
    reviewer: str = Field(min_length=1,max_length=160)
    note: str = Field(min_length=1,max_length=2000)

def annotation_run(run_id):
    root,state=completed_run(run_id)
    if not sc_results.is_reviewed(state):raise HTTPException(404,'Not a reviewed single-cell run')
    return root,state

@router.get('/results/{run_id}/annotation')
def annotation_status(run_id: str):
    root,_=annotation_run(run_id)
    try:return annotation.status(root)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.post('/results/{run_id}/annotation')
def start_annotation(run_id: str,request: AnnotationRequest):
    root,state=annotation_run(run_id)
    try:return annotation.start(root,state,request.reference,request.source,request.reviewed,request.top_markers)
    except RuntimeError as exc:raise HTTPException(409,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.post('/results/{run_id}/annotation/review')
def review_annotation(run_id: str,request: AnnotationReview):
    root,state=annotation_run(run_id)
    try:
        rows=[{'cluster':r.cluster,'cell_type':r.cell_type} for r in request.rows]
        return annotation.review(root,state,request.job_id,request.previous_review_id,rows,request.reviewer,request.note)
    except RuntimeError as exc:raise HTTPException(409,str(exc))
    except (ValueError,OSError,AttributeError) as exc:raise HTTPException(400,str(exc))

@router.get('/results/{run_id}/annotation/file/{name}')
def annotation_file(run_id: str,name: str,job_id: str,review_id: str | None = None):
    root,_=annotation_run(run_id)
    try:
        s=annotation.status(root)
        if s.get('job_id')!=job_id or s.get('review_id')!=review_id:raise HTTPException(409,'Annotation changed; refresh results')
        p=annotation.product(root,s,name)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))
    if p is None:raise HTTPException(404,'Annotation artifact unavailable')
    return FileResponse(p,media_type='text/plain; charset=utf-8',filename=name)

# v2.11: explicit PAGA/DPT extension of original reviewed single-cell graph.
from backend.services import trajectory_jobs as trajectory

class TrajectoryRequest(BaseModel):
    root_cell_id: str = Field(min_length=1,max_length=512)
    rationale: str = Field(min_length=1,max_length=2000)
    confirmed: bool = False

@router.get('/results/{run_id}/trajectory')
def trajectory_status(run_id: str):
    root,_=annotation_run(run_id)
    try:return trajectory.status(root)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.post('/results/{run_id}/trajectory',status_code=202)
def start_trajectory(run_id: str,request: TrajectoryRequest):
    root,state=annotation_run(run_id)
    try:return trajectory.start(root,state,request.root_cell_id,request.rationale,request.confirmed)
    except RuntimeError as exc:raise HTTPException(409,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/results/{run_id}/trajectory/file/{name}')
def trajectory_file(run_id: str,name: str,job_id: str):
    root,_=annotation_run(run_id)
    try:
        st=trajectory.status(root)
        if st.get('job_id')!=job_id:raise HTTPException(409,'Trajectory changed; refresh')
        p=trajectory.product(root,st,name)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))
    if p is None:raise HTTPException(404,'Trajectory artifact unavailable')
    return FileResponse(p,media_type='image/png' if name.endswith('.png') else 'text/plain; charset=utf-8',filename=name)

# v2.12: explicit, curated ligand–receptor expression support screen.
from backend.services import communication_jobs as communication

class CommunicationRequest(BaseModel):
    reference: str = Field(min_length=1,max_length=1024*1024)
    source: str = Field(min_length=1,max_length=1000)
    confirmed: bool = False
    senders: list[str] = Field(min_length=1,max_length=20)
    receivers: list[str] = Field(min_length=1,max_length=20)
    threshold: float = .1
    include_self: bool = False

@router.get('/results/{run_id}/communication')
def communication_status(run_id: str):
    root,_=annotation_run(run_id)
    try:return communication.status(root)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.post('/results/{run_id}/communication',status_code=202)
def start_communication(run_id: str,request: CommunicationRequest):
    root,state=annotation_run(run_id)
    try:return communication.start(root,state,request.reference,request.source,request.confirmed,request.senders,request.receivers,request.threshold,request.include_self)
    except RuntimeError as exc:raise HTTPException(409,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/results/{run_id}/communication/file/{name}')
def communication_file(run_id: str,name: str,job_id: str):
    root,_=annotation_run(run_id)
    try:
        st=communication.status(root)
        if st.get('job_id')!=job_id:raise HTTPException(409,'Communication job changed; refresh')
        p=communication.product(root,st,name)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))
    if p is None:raise HTTPException(404,'Communication artifact unavailable')
    return FileResponse(p,media_type='image/png' if name.endswith('.png') else 'text/plain; charset=utf-8',filename=name)

# v2.13: standalone, explicitly reviewed processed beta matrix workflow.
from backend.services import methylation_jobs as methylation

class MethylationInput(BaseModel):
    accession: str = Field(min_length=1,max_length=32)
    input_dir: str = Field(default='',max_length=2048)
    matrix: str = Field(min_length=1,max_length=255)
    metadata: str = Field(min_length=1,max_length=255)

class MethylationRequest(MethylationInput):
    treatment: str = Field(min_length=1,max_length=160)
    control: str = Field(min_length=1,max_length=160)
    provenance: str = Field(min_length=1,max_length=2000)
    confirmed: bool = False

@router.post('/methylation/inspect')
def inspect_methylation(request: MethylationInput):
    try:return methylation.preview(request.accession.upper(),request.input_dir,request.matrix,request.metadata)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.post('/methylation/execute',status_code=202)
def execute_methylation(request: MethylationRequest):
    try:return methylation.start(request.accession.upper(),request.input_dir,request.matrix,request.metadata,request.treatment,request.control,request.provenance,request.confirmed)
    except RuntimeError as exc:raise HTTPException(409,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/methylation/{run_id}')
def methylation_status(run_id: str):
    try:return methylation.status(run_id)
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/methylation/{run_id}/file/{name}')
def methylation_file(run_id: str,name: str):
    try:p=methylation.product(run_id,name)
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))
    if p is None:raise HTTPException(404,'Methylation artifact unavailable')
    return FileResponse(p,media_type='image/png' if name.endswith('.png') else 'application/gzip' if name.endswith('.gz') else 'text/plain',filename=name)

# v2.14: processed scATAC and paired RNA–ATAC workflow.
from backend.services import multiome_jobs as multiome

class MultiomeInput(BaseModel):
    accession: str = Field(min_length=1,max_length=32)
    input_dir: str = Field(default='',max_length=2048)
    paired: bool = False

class MultiomeRequest(MultiomeInput):
    min_peaks: int = Field(default=100,ge=1,le=10000)
    min_genes: int = Field(default=100,ge=1,le=10000)
    min_cells: int = Field(default=3,ge=1,le=100)
    source: str = Field(min_length=1,max_length=2000)
    confirmed: bool = False
    approve: bool = False

@router.post('/multiome/inspect')
def inspect_multiome(request: MultiomeInput):
    try:return multiome.preview(request.accession.upper(),request.input_dir,request.paired)
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.post('/multiome/execute',status_code=202)
def execute_multiome(request: MultiomeRequest):
    try:return multiome.start(request.accession.upper(),request.input_dir,request.paired,request.min_peaks,request.min_genes,request.min_cells,request.source,request.confirmed,request.approve)
    except RuntimeError as exc:raise HTTPException(409,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/multiome/{run_id}')
def multiome_status(run_id: str):
    try:return multiome.status(run_id)
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/multiome/{run_id}/file/{name}')
def multiome_file(run_id: str,name: str):
    try:p=multiome.product(run_id,name)
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))
    if p is None:raise HTTPException(404,'Multiome artifact unavailable')
    return FileResponse(p,media_type='image/png' if name.endswith('.png') else 'application/octet-stream' if name.endswith(('.gz','.h5ad')) else 'text/plain',filename=name)

# v2.15: deterministic printable report, no new model calls, read-only completed runs.
from fastapi.responses import Response
from backend.services import scientific_report

class ScienceReportRequest(BaseModel):
    family: str = Field(min_length=1,max_length=24)
    run_id: str = Field(min_length=32,max_length=32)
    include_extensions: bool = True

def report_sections(root,state,include_extensions):
    single=sc_results.is_reviewed(state)
    mapping=sc_results.SC_PRODUCTS if single else RESULT_FILES
    mapping=dict(mapping,**{'data_profile.json':'explore','data_summary.txt':'explore'})
    artifacts=[(n,safe_product(root,stage,n)) for n,stage in sorted(mapping.items())]
    audit_path=root/'numerical_audit.json'
    audit={'status':'not recorded','note':'No stored independent numerical audit in this report; analysis remains scientifically unvalidated.'}
    if audit_path.is_file() and regular(audit_path) and audit_path.stat().st_size<=1024*1024:
        audit=json.loads(audit_path.read_text(encoding='utf-8'))
    if single:audit={'status':'not_applicable','reason':'DESeq2 numerical audit is not applicable to the single-cell analysis.'}
    sections=[('Core analysis',{'recorded_numerical_audit':audit},artifacts)]
    if single and include_extensions:
        providers=[
            ('Marker genes',lambda:sc_results.marker_status(root),lambda st,n:sc_results.marker_product(root,st,n)),
            ('Cell type annotation',lambda:annotation.status(root),lambda st,n:annotation.product(root,st,n)),
            ('Gene regulatory network',lambda:ne_jobs.status(root,'grn'),lambda st,n:ne_jobs.product(root,'grn',st,n)),
            ('Pathway enrichment',lambda:ne_jobs.status(root,'enrichment'),lambda st,n:ne_jobs.product(root,'enrichment',st,n)),
            ('Trajectory',lambda:trajectory.status(root),lambda st,n:trajectory.product(root,st,n)),
            ('Cell communication',lambda:communication.status(root),lambda st,n:communication.product(root,st,n))]
        for label,get_state,get_product in providers:
            try:
                current=get_state()
                if current.get('status')=='completed':
                    sections.append((label,{k:current[k] for k in ('status','job_id','review_id','image_id','configuration','numerical_checks') if k in current},[(n,get_product(current,n)) for n in current.get('files',[])]))
                else:sections.append((label,{'status':current.get('status','unknown'),'note':'No completed extension included.'},[]))
            except (ValueError,OSError) as exc:sections.append((label,{'status':'unavailable','reason':str(exc)[:300]},[]))
    return sections

@router.post('/scientific-report')
def create_science_report(request: ScienceReportRequest):
    if request.family not in ('dynamic','methylation','multiome'):raise HTTPException(400,'Unknown execution family')
    if not executor.LOCK.acquire(blocking=False):raise HTTPException(409,'Another local execution is active; wait before generating a consistent report')
    try:
        rid=request.run_id
        if request.family=='dynamic':
            root,state=completed_run(rid)
            sections=report_sections(root,state,request.include_extensions)
            provenance={'execution_status':state['status'],'steps':[{k:x[k] for k in ('stage','attempt','status','generator','image_id') if k in x} for x in state.get('steps',[])],
                        'dependency_environments':state.get('dependency_environments',[])}
            accession=state.get('accession','Unknown');objective=state.get('objective','')
        else:
            module=methylation if request.family=='methylation' else multiome
            state=module.status(rid)
            if state.get('status')!='completed':raise HTTPException(409,'Run is not completed')
            cfg=state.get('configuration',{})
            accession=cfg.get('accession','Unknown')
            objective=('Reviewed two-group processed methylation: '+str(cfg.get('treatment',''))+' vs '+str(cfg.get('control',''))) if request.family=='methylation' else ('Paired RNA–ATAC integration baseline' if cfg.get('paired') else 'Processed scATAC clustering')
            provenance={'execution_status':state['status'],'configuration':cfg,'image_id':state.get('image_id'),'dependency_environments':state.get('dependency_environments',[])}
            sections=[('Completed analysis',{'recorded_numerical_checks':state.get('numerical_checks',{'status':'not recorded'})},[(n,module.product(rid,n)) for n in state.get('files',[])])]
        content=scientific_report.render(request.family,rid,accession,objective,provenance,sections)
        return Response(content=content,media_type='text/html',headers={'Content-Disposition':f'attachment; filename="GEO_report_{rid}.html"','X-Content-Type-Options':'nosniff','Cache-Control':'no-store'})
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError,KeyError) as exc:raise HTTPException(400,str(exc))
    finally:executor.LOCK.release()

# v2.16: comparison against user-supplied independent reference artifacts.
from backend.services import benchmark_jobs
from backend.services.benchmark_math import config as benchmark_config

class BenchmarkRequest(BaseModel):
    family: str = Field(min_length=1,max_length=24)
    run_id: str = Field(min_length=32,max_length=32)
    kind: str = Field(min_length=1,max_length=24)
    modality: str = Field(default='atac',max_length=24)
    reference: str = Field(min_length=1,max_length=32*1024*1024)
    source: str = Field(min_length=1,max_length=1000)
    context: str = Field(min_length=1,max_length=4000)
    confirmed: bool = False
    min_coverage: float = .95
    min_agreement: float = .99
    effect_atol: float = .01
    fdr_atol: float = .001
    min_ari: float = .90

@router.post('/benchmark')
def create_benchmark(request: BenchmarkRequest):
    try:
        rid=request.run_id;family=request.family;kind=request.kind;label='cluster'
        if family=='dynamic':
            root,state=completed_run(rid)
            single=sc_results.is_reviewed(state)
            if kind=='deseq2' and not single:artifact=safe_product(root,'analysis','deseq2_results.tsv')
            elif kind=='clusters' and single:artifact=safe_product(root,'report','cluster_assignments.tsv')
            else:raise ValueError('Benchmark kind does not match completed run type')
        elif family=='methylation' and kind=='methylation':
            artifact=methylation.product(rid,'differential_methylation.tsv.gz')
        elif family=='multiome' and kind=='clusters':
            if request.modality not in ('atac','rna','integrated'):raise ValueError('Invalid embedding modality')
            state=multiome.status(rid)
            if request.modality!='atac' and not state.get('configuration',{}).get('paired'):raise ValueError('Modality absent in this run')
            label=request.modality+'_cluster';artifact=multiome.product(rid,'cell_embeddings.tsv')
        else:raise ValueError('Unknown or incompatible benchmark type')
        cfg=benchmark_config(request.min_coverage,request.min_agreement,request.effect_atol,request.fdr_atol,request.min_ari)
        return benchmark_jobs.create(artifact,rid,family,kind,label,request.reference,request.source,request.context,request.confirmed,cfg)
    except RuntimeError as exc:raise HTTPException(409,str(exc))
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError,KeyError) as exc:raise HTTPException(400,str(exc))

@router.get('/benchmark/{benchmark_id}')
def get_benchmark(benchmark_id: str):
    try:return benchmark_jobs.status(benchmark_id)
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))

@router.get('/benchmark/{benchmark_id}/file/{name}')
def benchmark_file(benchmark_id: str,name: str):
    try:p=benchmark_jobs.product(benchmark_id,name)
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError) as exc:raise HTTPException(400,str(exc))
    if p is None:raise HTTPException(404,'Benchmark artifact unavailable')
    return FileResponse(p,media_type='application/gzip' if name.endswith('.gz') else 'text/plain',filename=name)

# v2.17: read-only research snapshots, explicitly consented local downloads.
from backend.services import research_bundle

class BundleRequest(BaseModel):
    family: str = Field(min_length=1,max_length=24)
    run_id: str = Field(min_length=32,max_length=32)
    include_inputs: bool = False
    include_logs: bool = False
    confirmed: bool = False

@router.post('/research-bundle')
def create_research_bundle(request: BundleRequest):
    if not request.confirmed:raise HTTPException(400,'Confirm that this archive may contain sensitive research information')
    if not executor.LOCK.acquire(blocking=False):raise HTTPException(409,'Another local execution is active; wait before exporting')
    try:
        rid=request.run_id;family=request.family
        if family=='dynamic':root,state=completed_run(rid)
        elif family in ('methylation','multiome'):
            module=methylation if family=='methylation' else multiome
            root=module.path_for(rid);state=module.status(rid)
        elif family=='benchmark':
            root=benchmark_jobs.run_path(rid);state=benchmark_jobs.status(rid)
        else:raise ValueError('Unknown execution family')
        if state.get('status') not in ('executed_unvalidated','completed','meets_reference_thresholds','below_reference_thresholds','inconclusive'):
            raise HTTPException(409,'Run is not completed')
        content=research_bundle.build(root,state,family,request.include_inputs,request.include_logs)
        return Response(content=content,media_type='application/zip',headers={'Content-Disposition':f'attachment; filename="GEO_bundle_{rid}.zip"','Cache-Control':'no-store','X-Content-Type-Options':'nosniff'})
    except FileNotFoundError as exc:raise HTTPException(404,str(exc))
    except (ValueError,OSError,KeyError,TypeError) as exc:raise HTTPException(400,str(exc))
    finally:executor.LOCK.release()
