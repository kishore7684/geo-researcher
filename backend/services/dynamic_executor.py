"""Dynamic v2: local, single-worker, stage-by-stage experimental runner."""
import json
import os
import re
import shutil
import subprocess
import threading
import stat
import time
from backend.services import run_control as control
from pathlib import Path
from uuid import uuid4
from backend.services.dataset_inspector import candidates, inspect_directory, regular, inspect_file
from backend.services.execution_state import save, read_state, write_json, TERMINAL
from backend.services.dynamic_llm import generate, build_prompt, generate_plan, build_agent_prompt, LLMConnectionError, response_metadata
from backend.services.data_explorer import explore_directory, evidence_summary, contradicted_raw_absence
from backend.services.count_preparation import choose_count_table, preparation_code, reviewed_design
from backend.services.verified_deseq2 import requested, contrast_for, analysis_code, REPORT
from backend.services.input_review import MANIFEST, staged_selection
from backend.services.dependency_manager import (DependencyManager, DependencyApprovalRequired, DependencyBuildError, validate_profiles, required_profiles, reject_install_commands, error_profile, profile_instruction, registered_imports)
from backend.services.matrix_inspection import requested_inspection, selected_file, script_for
from backend.services import reviewed_single_cell as single_cell
from backend.services import count_qc_contract as count_qc
from backend.services import agent_runtime as agent
from backend.services.library_contract import guidance, check_python_api
from backend.services.stage_validation import resolve_obvious_paths, validate_code, validate_output
from backend.services.stage_handoff import (artifact_schema, repair_missing_stdlib_imports,
    passthrough_spec, validate_passthrough, runtime_refusal, contradicted_column_absence, repair_numpy_json_scalars)

PROJECT = Path(__file__).resolve().parents[2]
ROOT = PROJECT/'data'/'dynamic_runs_v2'
DATA_ROOT = PROJECT/'data'/'geo'
IMAGE = 'geo-dynamic:0.1'
LOCK = threading.Lock()
ACTIVE = set()
STAGES = [
 ('preprocess','Generate and execute preparation or inspection/QC code using measured data profile. Do not block here: if design is uncertain, write verified facts and unresolved requirements; analysis can block later.'),
 ('analysis','Use prepared data from /previous/preprocess. Compute the requested numerical or statistical analysis; simple summaries do not require a biological model. For scientific inference, validate design and contrasts. Save actual results in the requested files. Block if essential evidence is insufficient.'),
 ('report','Analysis already executed successfully. Read actual /previous/analysis artifacts and produce the requested report files (and plots when applicable). Even descriptive or arithmetic results need a report. Do not rerun inference, invent claims or report nonexistent results; document limitations.')
]

class InfrastructureError(RuntimeError): pass

def run_path(run_id):
    if not re.fullmatch(r'[0-9a-f]{32}',run_id):
        raise ValueError('Invalid run ID')
    return ROOT/run_id

def resolve_source(accession, input_dir):
    if not re.fullmatch(r'GSE\d+', accession): raise ValueError('Invalid GEO accession')
    allowed = (DATA_ROOT/accession).resolve()
    if not allowed.is_relative_to(DATA_ROOT.resolve()): raise ValueError('Invalid accession folder')
    source = Path(input_dir).expanduser().resolve(strict=True) if input_dir else allowed
    if not source.is_dir() or not source.is_relative_to(allowed):
        raise ValueError('Input must be inside data/geo/'+accession+' (or its subdirectory)')
    return source

def preflight():
    for cmd in [['docker','info','--format','{{.OSType}}'],['docker','image','inspect',IMAGE,'--format','{{.Id}}']]:
        try:
            p = subprocess.run(cmd,capture_output=True,text=True,timeout=30)
        except (OSError,subprocess.TimeoutExpired) as e:
            raise InfrastructureError('Docker unavailable: '+str(e)) from e
        if p.returncode:
            raise InfrastructureError('Docker/image unavailable. Open Docker Desktop and verify the image. '+p.stderr[-500:])
        if cmd[1]=='info' and p.stdout.strip()!='linux':
            raise InfrastructureError('Docker must use Linux containers')
    return p.stdout.strip()

def docker_execute(source, previous, script, out, log, image=None):
    control.check()
    c=control.current()
    name=('geo-workspace-'+c.job_id+'-' if c else 'geo-v2-')+uuid4().hex
    cpus,memory,stage_seconds=control.limits()
    interpreter='python3' if script.suffix=='.py' else 'Rscript'
    # Docker --mount syntax uses commas as separators; reject ambiguous paths.
    for path in (source,previous,script.parent,out):
        if ',' in str(path): raise InfrastructureError('Docker mount paths cannot contain commas')
    args=['docker','run','--rm','--name',name,'--network','none','--read-only',
          '--cap-drop','ALL','--security-opt','no-new-privileges','--user','65534:65534',
          '--memory',str(memory)+'g','--cpus',str(cpus),'--pids-limit','128','--ulimit','fsize=67108864:67108864',
          '--tmpfs','/tmp:rw,nosuid,nodev,size=512m','-e','HOME=/tmp','-e','MPLCONFIGDIR=/tmp',
          '-e','OPENBLAS_NUM_THREADS='+str(cpus),'-e','OMP_NUM_THREADS='+str(cpus),'-e','MPLBACKEND=Agg',
          '-e','XDG_CACHE_HOME=/tmp','-e','NUMBA_CACHE_DIR=/tmp/numba','-e','NUMBA_NUM_THREADS='+str(cpus)]
    if c:args += ['--label','org.georesearch.workspace-job='+c.job_id]
    for path,target,ro in [(source,'/inputs',True),(previous,'/previous',True),(script.parent,'/script',True),(out,'/work',False)]:
        args += ['--mount',f'type=bind,source={path},target={target}'+(',readonly' if ro else '')]
    args += ['-w','/work',image or IMAGE,interpreter,'/script/'+script.name]
    proc=None
    # Bound retained log data even for noisy scripts. Stream to drain stdout.
    try:
        proc=subprocess.Popen(args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        def drain():
            head_limit=960*1024
            tail_limit=48*1024
            total=0; overflow=bytearray(); dropped=False
            with log.open('wb') as f:
                while True:
                    chunk=proc.stdout.read(8192)
                    if not chunk: break
                    kept=chunk[:max(0,head_limit-total)]
                    f.write(kept);total+=len(kept)
                    rest=chunk[len(kept):]
                    if rest:
                        overflow.extend(rest)
                        if len(overflow)>tail_limit:
                            del overflow[:-tail_limit];dropped=True
                if dropped:f.write(b'\n[log middle omitted; final traceback retained]\n')
                f.write(overflow)
        thread=threading.Thread(target=drain,daemon=True); thread.start()
        if not c:
            try: rc=proc.wait(timeout=600)
            except subprocess.TimeoutExpired:
                subprocess.run(['docker','rm','-f',name],capture_output=True,timeout=30)
                proc.kill(); rc=124
        else:
            deadline=time.monotonic()+stage_seconds
            try:
                while True:
                    control.check()
                    try:rc=proc.wait(timeout=1);break
                    except subprocess.TimeoutExpired:
                        if time.monotonic()>=deadline:raise control.StopRun('Container stage time limit reached')
            except Exception:
                removed=subprocess.run(['docker','rm','-f',name],capture_output=True,timeout=30)
                if removed.returncode and proc.poll() is None:raise InfrastructureError('Container removal failed; inspect Docker before retrying')
                if proc.poll() is None:proc.kill()
                proc.wait(timeout=10);thread.join(timeout=10)
                raise
        thread.join(timeout=10)
    except OSError as e:
        raise InfrastructureError(str(e)) from e
    finally:
        if proc and proc.poll() is None: proc.kill()
    tail=log.read_bytes()[-3000:].decode('utf-8','replace') if log.exists() else ''
    if rc in (125,126,127) or 'failed to connect to the docker API' in tail:
        raise InfrastructureError('Docker execution could not start: '+tail)
    return rc,tail

def artifacts(folder):
    result=[]; total=0
    for p in folder.iterdir():
        if not regular(p): raise ValueError('Only regular, top-level output files are supported')
        size=p.stat().st_size; total+=size
        if len(result)>=50 or total>256*1024*1024: raise ValueError('Output limit exceeded')
        if size==0: continue
        item={'name':p.name,'bytes':size}
        if p.name.lower().endswith(('.csv','.tsv','.txt','.md','.json')):
            with p.open('rb') as f: item['preview']=f.read(650).decode('utf-8','replace')
        schema=artifact_schema(p)
        if schema is not None:item['schema']=schema
        result.append(item)
    if not result: raise ValueError('No nonempty output files')
    return result

def start(accession, objective, input_dir, metadata=None, plan=None, dependency_profiles=None):
    approved=validate_profiles(dependency_profiles if dependency_profiles is not None else [])
    source=resolve_source(accession,input_dir)
    candidates(source)
    if not LOCK.acquire(blocking=False): raise RuntimeError('Another dynamic run is active')
    run=ROOT/uuid4().hex
    try:
        run.mkdir(parents=True)
        state={'run_id':run.name,'accession':accession,'objective':objective,'status':'queued','stage':'queued','completed':0,'total':2 if requested_inspection(objective) else len(single_cell.STAGES)+1 if single_cell.requested(objective) else len(STAGES)+1,'steps':[],'directory':str(run),'scientific_validation':'not independently validated','dependency_profiles':approved,'dependency_environments':[]}
        save(run,state)
        ACTIVE.add(run.name)
        thread=threading.Thread(target=worker,args=(run,state,source,metadata or {},plan or {}),daemon=True)
        thread.start()
        return state.copy()
    except Exception:
        ACTIVE.discard(run.name); LOCK.release(); raise

def worker(run,state,source,metadata,plan,*,final_validator=None):
    try:
        control.check()
        save(run,state,status='running',stage='Docker preflight')
        image_id=preflight()
        control.check()
        dependencies=DependencyManager(IMAGE,image_id,state.get('dependency_profiles',[]),run)
        inputs=run/'inputs'; inputs.mkdir()
        previous=run/'previous'; previous.mkdir()
        for file in candidates(source): shutil.copy2(file,inputs/file.name)
        if requested(state['objective']) and (source/MANIFEST).exists():
            manifest=source/MANIFEST
            if not regular(manifest) or manifest.stat().st_size>1024*1024:
                raise ValueError('Unsafe reviewed count selection')
            shutil.copy2(manifest,inputs/MANIFEST)
        save(run,state,stage='Deterministic data exploration')
        inventory=inspect_directory(inputs)
        exploration=explore_directory(inputs)
        summary=evidence_summary(exploration)
        target=previous/'explore'; target.mkdir()
        write_json(target/'data_profile.json',exploration)
        (target/'data_summary.txt').write_text(summary,encoding='utf-8')
        state['steps'].append({'stage':'explore','attempt':1,'status':'passed_execution','reason':'Deterministic numerical inspection; not scientific validation.', 'artifacts':artifacts(target)})
        save(run,state,completed=state['completed']+1)
        write_json(run/'context.json', {'metadata':metadata,'objective':state['objective'],'advisory_plan':plan,'files':inventory,'data_profile':exploration,'image_id':image_id})
        # Prefer structured GEO values; never ask the LLM to recover unseen metadata.
        evidence={k:metadata.get(k) for k in ('accession','organism','technology','sample_count','sample_conditions','title')}
        history=[]
        inspection=requested_inspection(state['objective'])
        inspection_file=None
        if inspection:
            try: inspection_file=selected_file(state['objective'],inventory)
            except ValueError as e:
                save(run,state,status='blocked',error=str(e)); return
            save(run,state,total=2)
        sc_spec=None
        if single_cell.requested(state['objective']):
            try: sc_spec=single_cell.parse(state['objective'],inventory)
            except ValueError as e:
                save(run,state,status='blocked',error=str(e)); return
            save(run,state,total=len(single_cell.STAGES)+1)
        qc_spec=qc_ref=None
        if count_qc.requested(state['objective']):
            try:
                qc_spec=count_qc.parse(state['objective'],inventory)
                qc_ref=count_qc.reference(inputs,qc_spec)
            except ValueError as e:
                save(run,state,status='blocked',stage='explore',error=str(e));return
            save(run,state,count_qc_validation='pending')
        agent_plan=None
        if agent.requested(state['objective']):
            output_contract=agent.parse_output_contract(state['objective'])
            if output_contract and output_contract.get('mode')=='single_script':
                control.check()
                agent_plan=agent.single_script_plan(output_contract)
                save(run,state,agent_mode='single_script',agent_plan_attempts=[])
            else:
                save(run,state,agent_mode='planned')
                problem=''
                save(run,state,stage='Planning',agent_plan_attempts=[])
                for plan_attempt in range(1,agent.MAX_PLAN_ATTEMPTS+1):
                    control.check()
                    try:
                        agent_plan=generate_plan(state['objective'],inventory,summary,run/f'agent_plan_attempt_{plan_attempt}.json',problem)
                        control.check()
                        agent_plan=agent.bind_output_contract(agent_plan,output_contract)
                        state['agent_plan_attempts'].append({'attempt':plan_attempt,'status':'accepted',**response_metadata(run/f'agent_plan_attempt_{plan_attempt}.json')})
                        break
                    except LLMConnectionError as e:
                        state['agent_plan_attempts'].append({'attempt':plan_attempt,'status':'infrastructure_error','error':str(e),**response_metadata(run/f'agent_plan_attempt_{plan_attempt}.json')})
                        raise
                    except (ValueError,KeyError,TypeError) as e:
                        problem=str(e)[:500]
                        state['agent_plan_attempts'].append({'attempt':plan_attempt,'status':'retryable_error','error':problem,**response_metadata(run/f'agent_plan_attempt_{plan_attempt}.json')})
                        save(run,state)
                if not agent_plan:
                    save(run,state,status='failed',error=f'Agent plan invalid after {agent.MAX_PLAN_ATTEMPTS} attempts: '+problem);return
            save(run,state,agent_plan=agent_plan,total=len(agent_plan)+1)
        if final_validator is not None and not agent_plan:
            raise ValueError('Independent final validator requires an agent task.')
        count_spec=None if inspection or sc_spec or qc_spec or agent_plan else choose_count_table(exploration,state['objective'])
        verified=not inspection and not sc_spec and requested(state['objective'])
        if verified and (inputs/MANIFEST).exists():
            try: count_spec=staged_selection(inputs,exploration)
            except (ValueError,OSError,KeyError,TypeError) as e:
                save(run,state,status='blocked',stage='analysis',error=str(e)); return
        contrast=None
        if verified and not count_spec:
            reason='Verified two-group workflow requires one unambiguous raw-labeled integer table or a reviewed count selection. Use a custom reviewed workflow for other inputs.'
            save(run,state,status='blocked',stage='analysis',error=reason); return
        planned_by_id={p['id']:p for p in agent_plan or []}
        stage_list=([(p['id'],p['task']) for p in agent_plan] if agent_plan else STAGES[:1] if inspection else single_cell.STAGES if sc_spec else STAGES)
        for stage,instruction in stage_list:
            control.check()
            planned=planned_by_id.get(stage)
            phase=planned['phase'] if planned else stage
            if qc_spec:instruction=count_qc.instruction(stage,qc_spec,qc_ref)
            if count_spec and stage=='analysis':
                design,reason=reviewed_design(inputs,count_spec)
                if reason:
                    state['steps'].append({'stage':'analysis','attempt':1,'status':'blocked','reason':reason})
                    save(run,state,stage='analysis',status='blocked',error=reason); return
                if verified:
                    try: contrast=contrast_for(state['objective'],design)
                    except ValueError as e:
                        reason=str(e)
                        state['steps'].append({'stage':'analysis','attempt':1,'status':'blocked','reason':reason})
                        save(run,state,stage='analysis',status='blocked',error=reason); return
                evidence['reviewed_sample_metadata']=design
                instruction='R DESeq2 only. Read /previous/preprocess/counts.tsv (gene_id then raw columns), sample_identifiers.tsv and qc.json. Read /inputs/sample_metadata.tsv with sample_id, condition, biological_unit; align counts by exact sample_id. Treat it as researcher-reviewed design, not independent proof. Never infer biological independence. Block if design/contrast cannot be established. Write /work/deseq2_results.tsv with gene_id, log2FoldChange, pvalue, padj; /work/methods.txt stating design, contrast, provenance and limitations.'
            if count_spec and stage=='report':
                instruction='Use /previous/analysis/deseq2_results.tsv and methods.txt. Generate real PNG plot(s) from actual results and /work/report.txt. Do not rerun inference or invent results.'
            if stage=='preprocess' and not (inspection or sc_spec or count_spec) and passthrough_spec(state['objective']):
                instruction += ' Explicit table pass-through requested: preserve every original column name, order, row and value; save without adding an index.'
            feedback=''
            last_runtime_failure=''
            done=False
            retry_result=None
            repair=None
            attempts=agent.MAX_ATTEMPTS if planned else 3
            for attempt in range(1,attempts+1):
                control.check()
                folder=run/f'{stage}_attempt_{attempt}'; folder.mkdir()
                scriptdir=folder/'script'; scriptdir.mkdir()
                out=folder/'output'; out.mkdir(); out.chmod(0o777)
                record={'stage':stage,'attempt':attempt,'status':'generating'}
                if planned:record.update(title=planned['title'],phase=phase,expected_outputs=planned['outputs'])
                state['steps'].append(record)
                save(run,state,stage=stage,attempt=attempt)
                package_guidance=profile_instruction(state.get('dependency_profiles',[]))+' '+guidance(state.get('dependency_profiles',[]),phase)
                if planned:
                    prompt=build_agent_prompt(stage,planned,state['objective'],inventory,history,feedback,summary,package_guidance,repair)
                else:
                    prompt=build_prompt(stage+': '+instruction+' '+package_guidance,state['objective'],evidence,inventory,history,feedback,summary,repair=repair)
                (folder/'prompt.txt').write_text(prompt,encoding='utf-8')
                code='';result=None;needed=set()
                try:
                    if inspection:
                        result={'action':'run','language':'python','code':script_for(inspection_file),'reason':'Trusted bounded matrix inspection; no LLM, orientation or expression units inferred.'}
                        record['generator']='deterministic'
                    elif sc_spec:
                        result={'action':'run','language':'python','code':single_cell.script_for(stage,sc_spec),'reason':'Reviewed single-cell counts workflow; trusted atomic stage, no LLM.'}
                        record['generator']='deterministic'
                    elif count_spec and stage=='preprocess':
                        result={'action':'run','language':'python','code':preparation_code(count_spec),'reason':'Trusted raw-count table extraction; no biological design inferred.'}
                        record['generator']='deterministic'
                    elif verified and stage in ('analysis','report'):
                        result={'action':'run','language':'r','code':analysis_code(contrast) if stage=='analysis' else REPORT,
                                'reason':'Explicit verified two-group workflow; generated from reviewed contrast, not LLM.'}
                        record['generator']='deterministic'
                    elif retry_result is not None:
                        result=retry_result; retry_result=None
                        record['generator']='llm_retry_same_script'
                    else:
                        result=generate(prompt,folder/'llm_raw.json')
                        record['generator']='llm'
                        record.update(response_metadata(folder/'llm_raw.json'))
                    control.check()
                    record['reason']=result['reason']
                    if result['action']=='block':
                        if planned:
                            # A model-only abstention is not verified evidence that a
                            # dataset is unsuitable. Let the bounded repair loop ask
                            # for an actual inspection/correction or a precise missing
                            # prerequisite. Do not run invented data or bypass review.
                            context=agent.bounded(last_runtime_failure[-480:],480) if last_runtime_failure else 'No failed script execution establishes this claim.'
                            raise ValueError('Model abstention: '+agent.bounded(result['reason'],450)+
                                '. Prior execution evidence: '+context+
                                '. Repair code or inspect actual inputs with executable code. If essential scientific prerequisites truly are missing, state the specific missing evidence and do not fabricate results.')
                        if (stage=='report' and any(step['stage']=='analysis' for step in history)) or (planned and phase=='report' and history):
                            # Report is reached only after successful analysis. Retry a
                            # mistaken refusal, but never synthesize a fake report or
                            # turn a missing deliverable into a successful run.
                            raise ValueError('Reporting must read actual completed analysis artifacts and save the requested report. No new inference is required; report available results and limitations. Model reason: '+result['reason'])
                        if stage=='preprocess':
                            raise ValueError('Preprocessing must generate inspection/QC code; do not block before execution. Model reason: '+result['reason'])
                        if qc_spec and stage=='analysis':
                            raise ValueError('Descriptive count QC needs only the already numerically validated prepared matrix, not biological replicates or experimental design. Generate the requested per-sample calculations. Model reason: '+result['reason'])
                        if (phase=='analysis' or planned) and (runtime_refusal(result['reason'],last_runtime_failure) or contradicted_column_absence(result['reason'],history)):
                            raise ValueError('Previous error was a script execution failure, not established scientific infeasibility. Inspect actual prepared file headers and repair the code; never invent missing data. '+result['reason'])
                        if contradicted_raw_absence(result['reason'],exploration):
                            raise ValueError('Model refusal contradicts measured raw-column evidence. Reinspect data_profile.json and distinguish numerical availability from scientific design. '+result['reason'])
                        record['status']='blocked'; save(run,state,status='blocked',error=result['reason']); return
                    script=scriptdir/(stage+('.py' if result['language']=='python' else '.R'))
                    code=resolve_obvious_paths(result['code'],inventory) if record['generator'] in ('llm','llm_retry_same_script') else result['code']
                    if record['generator']!='deterministic' and result['language']=='python':
                        code,repaired=repair_missing_stdlib_imports(code)
                        if repaired:record['code_repairs']=['Inserted missing standard-library import: '+name for name in repaired]
                        code,json_count=repair_numpy_json_scalars(code)
                        if json_count:record.setdefault('code_repairs',[]).append(f'Added numeric-only NumPy scalar JSON encoder to {json_count} call(s)')
                    validate_code(code,stage,result['language'],bool(count_spec))
                    if record['generator']!='deterministic': reject_install_commands(code)
                    if result['language']=='python': compile(code,'<generated>','exec')
                    script.write_text(code,encoding='utf-8')
                    record.update(status='validating_code',script=str(script.relative_to(run)), code_preview=code[:6000], language=result['language'])
                    save(run,state)
                    if record['generator']!='deterministic' and result['language']=='python':
                        check_python_api(code,phase,registered_imports())
                    def installing(profiles):
                        record['status']='installing_dependencies'
                        record['dependency_profiles']=profiles
                        save(run,state,stage=stage+' — preparing dependencies')
                    needed=required_profiles(code,result['language'])
                    image=dependencies.ensure(needed,installing)
                    control.check()
                    state['dependency_environments']=dependencies.records
                    record.update(status='executing',image_id=image)
                    save(run,state,stage=stage)
                    if dependencies.active:
                        rc,tail=docker_execute(inputs,previous,script,out,folder/'execution.log',image=image)
                    else:
                        rc,tail=docker_execute(inputs,previous,script,out,folder/'execution.log')
                    control.check()
                    record.update(exit_code=rc,log_tail=tail)
                    if rc:
                        last_runtime_failure=f'Script exit {rc}: {tail}'
                        missing=error_profile(tail)-dependencies.active
                        diagnostic=agent.missing_dependency(tail)
                        if diagnostic:
                            diagnostic['matching_profiles']=sorted(error_profile(tail))
                            record['dependency_request']=diagnostic
                            state['dependency_request']=diagnostic
                        if missing and attempt<attempts and record['generator']!='deterministic':
                            needed=missing
                            dependencies.ensure(missing,installing)
                            state['dependency_environments']=dependencies.records
                            retry_result=dict(result,code=code)
                            raise ValueError('Missing approved dependency prepared. Retrying the same generated script in the new image.')
                        extra=''
                        if diagnostic and not diagnostic['matching_profiles']:
                            extra=' Missing package mapping: '+diagnostic['import']+'. Try a supported equivalent only if scientifically valid, or report the needed import for administrator review.'
                        raise ValueError(f'Script exit {rc}: {tail}'+extra)
                    outputs=artifacts(out)
                    if inspection and not any(a['name']=='matrix_inspection.json' for a in outputs):
                        raise ValueError('Missing required matrix_inspection.json')
                    if sc_spec and not single_cell.REQUIRED[stage].issubset({a['name'] for a in outputs}):
                        raise ValueError('Missing required reviewed single-cell artifacts')
                    validate_output(out,stage,bool(count_spec))
                    if stage=='preprocess' and not (inspection or sc_spec or count_spec):
                        validate_passthrough(state['objective'],inputs,out)
                    if qc_spec:
                        record['count_qc_check']=count_qc.validate_stage(stage,out,qc_ref)
                        record['reason'] += ' Independent check: '+record['count_qc_check']
                    if planned:
                        agent.check_outputs(planned,out)
                        agent.check_final_contract(planned.get('output_contract'),out)
                        if final_validator is not None and stage==agent_plan[-1]['id']:
                            # Trusted server-side acceptance hook, never selected
                            # or supplied by generated code, files or an API client.
                            control.check()
                            try:
                                final_validator(out)
                            except agent.ValidationMismatch:
                                record['independent_validation']='failed'
                                raise
                            except Exception as exc:
                                raise InfrastructureError('Independent validator failed to run: '+type(exc).__name__) from exc
                            control.check()
                            record['independent_validation']='passed'
                    # Only successful, regular artifacts are available to downstream stages.
                    target=previous/stage
                    shutil.copytree(out,target)
                    record.update(status='passed_execution',artifacts=outputs)
                    if qc_spec and stage=='analysis':state['count_qc_validation']='passed'
                    history.append({'stage':stage,'artifacts':outputs,'log_tail':tail[-400:]})
                    state.pop('dependency_request',None)
                    save(run,state,completed=state['completed']+1)
                    done=True; break
                except DependencyApprovalRequired as e:
                    record.update(status='blocked',reason=str(e))
                    record['required_dependency_profiles']=sorted(needed-dependencies.approved)
                    save(run,state,status='blocked',stage=stage,error=str(e)); return
                except DependencyBuildError as e:
                    record.update(status='dependency_error',error=str(e))
                    save(run,state,status='infrastructure_error',stage=stage,error=str(e)); return
                except LLMConnectionError as e:
                    record.update(status='infrastructure_error',error=str(e),**response_metadata(folder/'llm_raw.json'))
                    raise
                except InfrastructureError: raise
                except (ValueError,SyntaxError,KeyError,TypeError) as e:
                    record.update(response_metadata(folder/'llm_raw.json'))
                    control.check()
                    message=str(e)
                    cap=1800 if planned else 850
                    feedback=message if len(message)<=cap else message[:180]+' … '+message[-(cap-200):]
                    failed=code or (result.get('code','') if isinstance(result,dict) else '') or agent.failed_source(folder/'llm_raw.json')
                    if failed:
                        repair={'code':failed,'language':result.get('language','') if isinstance(result,dict) else ''}
                        if not record.get('code_preview'):record['code_preview']=failed[:6000]
                    record['error_category']='independent_validation' if isinstance(e,agent.ValidationMismatch) else 'model_abstention' if planned and isinstance(result,dict) and result.get('action')=='block' else agent.classify_error(message)
                    if feedback=='No nonempty output files':
                        feedback += '. Save computed output explicitly to /work/inspection.json, /work/results.tsv, or another appropriate nonempty file. print(), df.head(), and plots alone do not save files.'
                    record.update(status='retryable_error',error=feedback)
                    save(run,state)
                    if (verified or inspection or sc_spec) and record.get('generator')=='deterministic': break
            if not done:
                if qc_spec and state.get('count_qc_validation')!='passed':state['count_qc_validation']='not_completed'
                save(run,state,status='failed',error=f'{stage} failed after {attempt} attempt(s) (model/execution failure, not proof that data are unsuitable): {feedback}'); return
        control.check()
        if verified:
            from backend.services.numerical_audit import safe_audit
            assessment=safe_audit(run,state['objective'])
            write_json(run/'numerical_audit.json',assessment)
            state['numerical_validation']=assessment['status']
        save(run,state,status='executed_unvalidated',stage='finished')
    except control.StopRun as e:
        save(run,state,status='cancelled' if 'Cancellation' in str(e) else 'limit_reached',error=str(e))
    except (InfrastructureError,LLMConnectionError) as e:
        save(run,state,status='infrastructure_error',error=str(e))
    except Exception as e:
        save(run,state,status='failed',error=f'{type(e).__name__}: {str(e)[:1000]}')
    finally:
        ACTIVE.discard(run.name)
        LOCK.release()

def status(run_id):
    run=run_path(run_id); state=read_state(run)
    if state['status'] not in TERMINAL and run_id not in ACTIVE:
        save(run,state,status='interrupted',error='Backend restarted; begin a new run. Existing files are preserved.')
    return state
