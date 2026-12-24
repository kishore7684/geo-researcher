"""Bounded, read-only archival export. No code execution or arbitrary paths."""
import hashlib
import io
import json
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from backend.services.dataset_inspector import regular
from backend.services.agent_runtime import MAX_ATTEMPTS
from backend.services.single_cell_results import safe_directory

MAX_BYTES=768*1024*1024
MAX_ZIP=150*1024*1024
MAX_FILES=400
SAFE=re.compile(r'[a-zA-Z0-9_. -]+')
STAGE=re.compile(r'[a-z][a-z0-9_]{0,48}')
DEPS=re.compile(r'dependencies_[a-f0-9]{12}(?:_pip_freeze\.txt|_r_versions\.tsv|\.log)')
WINDOWS_RESERVED={'CON','PRN','AUX','NUL',*(f'COM{i}' for i in range(1,10)),*(f'LPT{i}' for i in range(1,10))}

def safe_path(root,rel):
    if not isinstance(rel,str):raise ValueError('Invalid recorded artifact')
    parts=rel.replace('\\','/').split('/')
    for part in parts:
        if (not part or part in ('.','..') or len(part)>200 or part.endswith((' ','.')) or
            any(ord(c)<32 or c in '<>:"|?*' for c in part) or part.split('.')[0].upper() in WINDOWS_RESERVED):
            raise ValueError('Unsafe archive path: '+rel[:200])
    p=root.joinpath(*parts)
    if not safe_directory(root):raise ValueError('Unsafe run directory')
    for d in (root.joinpath(*parts[:i]) for i in range(1,len(parts))):
        if not safe_directory(d):raise ValueError('Unsafe or missing directory: '+rel[:200])
    if not p.is_file() or not regular(p) or not p.resolve().is_relative_to(root.resolve()):
        raise ValueError('Unsafe or missing file: '+rel[:200])
    return p,'/'.join(parts)

def files_in(root,rel):
    d=root/rel
    if not d.exists():return []
    if not safe_directory(d) or not d.resolve().is_relative_to(root.resolve()):raise ValueError('Unsafe directory: '+rel)
    entries=sorted(d.iterdir(),key=lambda p:p.name)
    if len(entries)>MAX_FILES:raise ValueError('Too many files in '+rel)
    return [rel+'/'+p.name for p in entries]

def selection(root,state,family,include_inputs,include_logs):
    paths={};omitted=[];notes=[]
    def add(rel,category,required=True):
        if not required and not (root/rel).exists():
            notes.append('Not recorded: '+rel);return
        p,n=safe_path(root,rel)
        if n in paths:raise ValueError('Duplicate archive member: '+n)
        paths[n]=(p,category)
    if family=='benchmark':
        add('benchmark.json','provenance')
        allowed={'matched_records.tsv.gz','contingency.tsv','reference.tsv.gz','candidate.tsv','candidate.tsv.gz'}
        for n in state.get('files',[]):
            if n=='benchmark.json':continue
            if n not in allowed:raise ValueError('Unexpected benchmark artifact')
            if n.startswith(('reference.','candidate.')) and not include_inputs:
                p,n=safe_path(root,n);omitted.append((p,n))
            else:add(n,'snapshot' if n.startswith(('reference.','candidate.')) else 'result')
        notes.append('Benchmark comparison only; original analysis scripts are in the separate candidate analysis export.')
        return paths,omitted,notes
    add('state.json','provenance')
    if family=='dynamic':
        add('context.json','provenance',False)
        add('numerical_audit.json','provenance',False)
        stages=set()
        for step in state.get('steps',[]):
            if step.get('status')!='passed_execution':continue
            stage=step.get('stage','');attempt=step.get('attempt')
            if not isinstance(stage,str) or not STAGE.fullmatch(stage) or type(attempt)!=int or not 1<=attempt<=(MAX_ATTEMPTS if stage.startswith("agent_") else 3) or stage in stages:
                raise ValueError('Invalid successful-stage record')
            stages.add(stage)
            folder=f'{stage}_attempt_{attempt}'
            script=step.get('script')
            if script:
                script=script.replace('\\','/')
                if script not in (f'{folder}/script/{stage}.py',f'{folder}/script/{stage}.R'):
                    raise ValueError('Unexpected successful-stage script location')
                add(script,'script')
                if include_logs:add(folder+'/execution.log','log',False)
            elif stage!='explore':notes.append('No script recorded for '+stage)
            for artifact in step.get('artifacts',[]):
                name=artifact['name']
                if '/' in name or '\\' in name:raise ValueError('Unexpected nested artifact')
                add('previous/'+stage+'/'+name,'result')
            if not step.get('artifacts'):
                notes.append('No artifact manifest for '+stage)
        if not stages:raise ValueError('No successful stages recorded')
        notes.append('Only successful core stages included. Failed attempts, raw model responses, prompts and later extension jobs excluded.')
    else:
        scripts=('methylation_input.py','methylation_limma.R') if family=='methylation' else ('multiome_math.py','multiome_script.py')
        for name in scripts:add('scripts/'+name,'script')
        if family=='methylation':
            for stage in ('preprocess','analysis'):
                for name in files_in(root,'previous/'+stage):add(name,'result')
                if include_logs:add(stage+'.log','log',False)
        else:
            for name in state.get('files',[]):
                if '/' in name or '\\' in name:raise ValueError('Unexpected artifact')
                add('output/'+name,'result')
            if include_logs:add('execution.log','log',False)
    # Dependency manifests from the recorded run, never current host packages.
    for p in sorted(root.iterdir(),key=lambda x:x.name):
        if DEPS.fullmatch(p.name) and (include_logs or not p.name.endswith('.log')):
            add(p.name,'log' if p.name.endswith('.log') else 'environment')
    for rel in files_in(root,'inputs'):
        p,n=safe_path(root,rel)
        if include_inputs:add(n,'input')
        else:omitted.append((p,n))
    if not any(n.startswith('inputs/') for n in paths) and not omitted:
        notes.append('No frozen input snapshot found in this historical run.')
    return paths,omitted,notes

GUIDE="""# GEO Researcher research snapshot

Review the manifest, state and scripts before reuse. Scripts may be LLM-generated
and must not be executed blindly. This archive is not a self-contained installer,
a clinical product, an independently validated result, or a guarantee of rerun
equivalence. It does not contain Docker image layers or all historical dependencies.

Run verify_bundle.py with the archive path to check included bytes against the
manifest. SHA-256 checks detect accidental changes; they are not a digital signature.
The manifest also hashes omitted original inputs, allowing manual matching with
separately obtained files. Metadata, result tables and scripts may contain sample
identifiers, local paths or confidential information, even without original inputs.

For core dynamic runs, inspect state.json and context.json: successful stage scripts
are under <stage>_attempt_<n>/script, with the accepted outputs under previous/<stage>.
For methylation and multiome, scripts are in scripts/. Inputs are in inputs/ only
if explicitly included. The original engine mounted /inputs read-only, /previous
read-only, /script read-only, /work writable, with no network. Consult recorded
image IDs and dependency manifests; an image may not be available on another host.
Reconstruct the stage sequence in a fresh isolated workspace, with the same input
hashes and exact recorded environments; do not overwrite archived outputs.
Some old runs record mutable image tags or lack package versions. Seed and software
differences can affect results. Benchmark snapshots are comparisons, not rerun recipes.
"""
VERIFY='''"""Verify archived file hashes without extracting or executing scripts."""
import sys,zipfile,json,hashlib
with zipfile.ZipFile(sys.argv[1]) as z:
    m=json.loads(z.read("manifest.json"))
    expected={x["path"]:x for x in m["files"] if x["included"]}
    if len(z.namelist())!=len(set(z.namelist())) or set(z.namelist())!=set(expected)|{"manifest.json"}:
        raise SystemExit("Unexpected or duplicate archive members")
    for name,item in expected.items():
        h=hashlib.sha256();size=0
        with z.open(name) as f:
            for b in iter(lambda:f.read(1024*1024),b""):
                h.update(b);size+=len(b)
                if size>item["bytes"]:raise SystemExit("Size mismatch: "+name)
        if size!=item["bytes"] or h.hexdigest()!=item["sha256"]:
            raise SystemExit("Hash mismatch: "+name)
    print("Verified",len(expected),"included members. No scientific validation.")
'''

def build(root,state,family,include_inputs=False,include_logs=False):
    if family not in ('dynamic','methylation','multiome','benchmark'):raise ValueError('Unknown family')
    if family=='benchmark':
        if state.get('status') not in ('meets_reference_thresholds','below_reference_thresholds','inconclusive'):raise ValueError('Benchmark not completed')
    elif state.get('status')!=('executed_unvalidated' if family=='dynamic' else 'completed'):raise ValueError('Run not completed')
    paths,omitted,notes=selection(root,state,family,include_inputs,include_logs)
    names=list(paths)+[n for _,n in omitted]+['README.txt','verify_bundle.py','manifest.json']
    if len(names)>MAX_FILES or len({n.casefold() for n in names})!=len(names):raise ValueError('Too many or conflicting archive names')
    if sum(p.stat().st_size for p,_ in paths.values())+sum(p.stat().st_size for p,_ in omitted)>MAX_BYTES:
        raise ValueError('Snapshot exceeds 768 MiB source limit')
    rows=[];out=io.BytesIO();total=0
    def consume(p,n,category,included,z):
        nonlocal total
        expected=p.stat().st_size;h=hashlib.sha256();size=0
        with p.open('rb') as f:
            target=z.open(n,'w') if included else None
            try:
                for b in iter(lambda:f.read(1024*1024),b''):
                    size+=len(b);total+=len(b)
                    if size>expected or total>MAX_BYTES:raise ValueError('Snapshot changed or exceeds limit')
                    h.update(b)
                    if target:target.write(b)
                    if out.tell()>MAX_ZIP:raise ValueError('ZIP exceeds 150 MiB; omit inputs or logs, or select a smaller run')
            finally:
                if target:target.close()
        if size!=expected:raise ValueError('Snapshot changed during export')
        rows.append(dict(path=n,category=category,bytes=size,sha256=h.hexdigest(),included=included))
    with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=3) as z:
        for n,(p,cat) in sorted(paths.items()):consume(p,n,cat,True,z)
        for p,n in omitted:consume(p,n,'omitted_input',False,z)
        for n,data in [('README.txt',GUIDE.encode()),('verify_bundle.py',VERIFY.encode())]:
            z.writestr(n,data);rows.append(dict(path=n,category='guide',bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),included=True))
        manifest=dict(format='geo-research-bundle-v1',family=family,run_id=state.get('benchmark_id',state.get('run_id',root.name)),created_at=datetime.now(timezone.utc).isoformat(),status=state['status'],includes_original_inputs=include_inputs,includes_full_execution_logs=include_logs,notes=notes,files=rows,scientific_validation='not independently validated')
        z.writestr('manifest.json',json.dumps(manifest,indent=2,ensure_ascii=False))
    if out.tell()>MAX_ZIP:raise ValueError('ZIP exceeds 150 MiB')
    return out.getvalue()
