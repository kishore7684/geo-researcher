"""Approved dependency preparation in separate Docker build, never generated code/pip on host."""
import ast
import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

RECIPE_VERSION='1'
# Fixed registry. Only maintainers can extend it. Model output cannot supply package specs.
PROFILES={
 'single_cell': {
   'label':'Single-cell (Scanpy, AnnData, Leiden, UMAP)',
   'python':['scanpy[leiden]==1.11.5'],
   'imports':['scanpy','anndata','igraph','leidenalg','umap','numba','h5py','pynndescent','session_info2','legacy_api_wrap'],
   'smoke':['scanpy','anndata','leidenalg'], 'r':[]},
 'grn': {
   'label':'Gene regulatory networks (Arboreto / GRNBoost2)',
   # Arboreto 0.1.6 constructs an empty Dask metadata graph. The
   # newer dataframe backend rejects it; use the bounded legacy stack.
   'python':['arboreto==0.1.6','dask[complete]==2024.7.1','distributed==2024.7.1',
             'numpy==1.26.4','pandas==2.2.3','scikit-learn==1.5.2','scipy==1.13.1'],
   'imports':['arboreto','dask','distributed'],
   'smoke':['arboreto.algo'], 'r':[]},
 'enrichment': {
   'label':'Pathway analysis (GSEApy; local gene sets)',
   'python':['gseapy==1.1.8'],
   'imports':['gseapy'], 'smoke':['gseapy'], 'r':[]},
 'columnar': {
   'label':'Columnar tables (PyArrow / Feather / Parquet)',
   'python':['pyarrow==19.0.1'], 'imports':['pyarrow'], 'smoke':['pyarrow'], 'r':[]},
 'r_visualization': {
   'label':'R visualization (pheatmap, EnhancedVolcano)',
   'python':[], 'imports':[], 'smoke':[], 'r':['pheatmap','EnhancedVolcano']},
 'r_methylation': {
   'label':'R methylation (minfi)',
   'python':[], 'imports':[], 'smoke':[], 'r':['minfi']},
}
BASE_PY={'pandas','numpy','scipy','sklearn','matplotlib','seaborn','openpyxl'}
BASE_R={'DESeq2','limma','edgeR','base','stats','utils','graphics','grDevices','methods','datasets','BiocManager'}

# System administrator controls the file, not users or generated scripts.
# Read once at backend startup; no model-provided URLs, options or build code.
def load_local_profiles(path):
    path=Path(path)
    if not path.is_file() or path.is_symlink() or path.stat().st_size>64*1024:
        raise ValueError('Dependency profile config must be a regular JSON file <=64 KiB.')
    data=json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(data,dict) or len(data)>32:
        raise ValueError('Custom dependency profiles must be a JSON object (max 32).')
    result={}
    imports=set(BASE_PY)|{x for p in PROFILES.values() for x in p['imports']}
    rnames=set(BASE_R)|{x for p in PROFILES.values() for x in p['r']}
    for key,entry in data.items():
        if not re.fullmatch(r'[a-z][a-z0-9_]{0,47}',key) or key in PROFILES or not isinstance(entry,dict) or set(entry)!={'label','python','imports','smoke','r'}:
            raise ValueError('Invalid or conflicting custom dependency profile: '+str(key)[:60])
        label=entry['label']
        if not isinstance(label,str) or not 1<=len(label.strip())<=120:
            raise ValueError('Invalid dependency label: '+key)
        patterns={'python':r'[A-Za-z0-9][A-Za-z0-9_.-]*(?:\[[A-Za-z0-9_,.-]+\])?==[0-9][A-Za-z0-9_.+!-]*',
                  'imports':r'[A-Za-z_][A-Za-z0-9_]*',
                  'smoke':r'[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*)*',
                  'r':r'[A-Za-z][A-Za-z0-9.]*'}
        for field,pattern in patterns.items():
            values=entry[field]
            if not isinstance(values,list) or len(values)>24 or any(not isinstance(x,str) or len(x)>160 or not re.fullmatch(pattern,x) for x in values) or len(set(values))!=len(values):
                raise ValueError('Invalid '+field+' in '+key+'; Python requires fixed versions, no URLs or options.')
        if not entry['python'] and not entry['r']:
            raise ValueError('Empty dependency recipe: '+key)
        if entry['python'] and (not entry['imports'] or not entry['smoke']):
            raise ValueError('Python recipe requires import mapping and smoke imports: '+key)
        if any(x.split('.')[0] not in entry['imports'] for x in entry['smoke']):
            raise ValueError('Smoke import must be listed in imports: '+key)
        if imports.intersection(entry['imports']) or rnames.intersection(entry['r']):
            raise ValueError('Ambiguous or base package mapping: '+key)
        imports.update(entry['imports']);rnames.update(entry['r'])
        result[key]=entry
    return result

def _load_admin_config():
    configured=os.getenv('GEO_DEPENDENCY_PROFILES_FILE')
    default=Path(__file__).resolve().parents[2]/'config'/'dependency_profiles.local.json'
    if configured or default.exists():
        PROFILES.update(load_local_profiles(Path(configured) if configured else default))

_load_admin_config()

class DependencyApprovalRequired(ValueError): pass
class DependencyBuildError(RuntimeError): pass

def validate_profiles(values):
    if not isinstance(values,list) or any(not isinstance(x,str) or x not in PROFILES for x in values):
        raise ValueError('Unknown dependency profile; select from trusted registry.')
    return sorted(set(values))

def registered_imports():
    return {x for p in PROFILES.values() for x in p['imports']}

def catalog():
    return [{'id':k,'label':v['label'],'python':v['python'],'r':v['r']} for k,v in PROFILES.items()]

def required_profiles(code,language):
    imports=set()
    if language=='python':
        tree=ast.parse(code)
        for node in ast.walk(tree):
            if isinstance(node,ast.Import): imports.update(a.name.split('.')[0] for a in node.names)
            if isinstance(node,ast.ImportFrom) and node.module and node.level==0: imports.add(node.module.split('.')[0])
            # Common explicit dynamic imports, not a general code security parser.
            if isinstance(node,ast.Call) and node.args and isinstance(node.args[0],ast.Constant) and isinstance(node.args[0].value,str):
                fn=node.func
                if (isinstance(fn,ast.Name) and fn.id=='__import__') or (isinstance(fn,ast.Attribute) and fn.attr=='import_module'):
                    imports.add(node.args[0].value.split('.')[0])
        imports-=BASE_PY
        return {p for p,v in PROFILES.items() if imports.intersection(v['imports'])}
    # Handles library(foo), require("foo"), requireNamespace("foo"), foo::bar.
    imports.update(re.findall(r'\b(?:library|require|requireNamespace)\s*\(\s*[\'"]?([A-Za-z][A-Za-z0-9.]*)',code))
    imports.update(re.findall(r'\b([A-Za-z][A-Za-z0-9.]*)\s*::',code))
    return {p for p,v in PROFILES.items() if (imports-BASE_R).intersection(v['r'])}

def reject_install_commands(code):
    if re.search(r'(?im)^\s*[!%]\s*(?:pip|conda)\b|\b(?:pip3?|conda)\s+install\b|\b(?:install\.packages|BiocManager\s*::\s*install)\s*\(',code):
        raise ValueError('Install dependencies through approved profiles before execution, not inside generated scripts.')

def error_profile(tail):
    from backend.services.agent_runtime import missing_dependency
    request=missing_dependency(tail)
    if not request:return set()
    module=request['import']
    code='import '+module if request['language']=='python' else 'library('+module+')'
    # A dotted import may contain keywords; the diagnostic is data, not code.
    try:return required_profiles(code,request['language'])
    except SyntaxError:return set()

def profile_instruction(approved):
    values=validate_profiles(approved)
    # No runtime installer in the generated script. State exact imports allowed.
    py=sorted({i for p in values for i in PROFILES[p]['imports']})
    r=sorted({i for p in values for i in PROFILES[p]['r']})
    return 'Approved optional imports (installed if needed): Python '+(', '.join(py) or 'none')+'; R '+(', '.join(r) or 'none')+'. Never install inside script.'

def recipe_key(base_id,profiles):
    data={'recipe_version':RECIPE_VERSION,'base':base_id,'profiles':{k:PROFILES[k] for k in validate_profiles(profiles)}}
    return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()

def dockerfile(base_tag,base_id,profiles):
    # All interpolated tokens are trusted config or validated image identifiers.
    if not re.fullmatch(r'geo-dynamic:0\.1',base_tag): raise ValueError('Unsupported base image')
    ids=validate_profiles(profiles); key=recipe_key(base_id,ids)
    py=sorted({s for k in ids for s in PROFILES[k]['python']})
    smoke=sorted({s for k in ids for s in PROFILES[k]['smoke']})
    r=sorted({s for k in ids for s in PROFILES[k]['r']})
    lines=[f'FROM {base_tag}', 'USER root', f'LABEL org.georesearch.dependency-key="{key}"']
    if 'grn' in ids:
        # Scoped to the derived GRN image; leaves the base and other images unchanged.
        lines.append('ENV DASK_DATAFRAME__QUERY_PLANNING=False')
    if py:
        lines.append('RUN /opt/geo/bin/python -m pip --isolated install --no-cache-dir --only-binary=:all: --index-url https://pypi.org/simple '+ ' '.join("'"+p+"'" for p in py))
        lines.append('RUN /opt/geo/bin/python -m pip check')
        code='import importlib; '+ '; '.join('importlib.import_module('+repr(m)+')' for m in smoke)
        lines.append('RUN '+json.dumps(['/opt/geo/bin/python','-c',code]))
    if r:
        vector='c('+','.join(json.dumps(p) for p in r)+')'
        code='BiocManager::install('+vector+',ask=FALSE,update=FALSE); stopifnot(all(vapply('+vector+',requireNamespace,logical(1),quietly=TRUE)))'
        lines.append('RUN '+json.dumps(['Rscript','-e',code]))
    lines.append('WORKDIR /work')
    return '\n'.join(lines)+'\n'

def inspect_image(tag):
    result=subprocess.run(['docker','image','inspect',tag],capture_output=True,text=True,timeout=30)
    if result.returncode:return None
    data=json.loads(result.stdout)[0]
    return {'id':data['Id'],'label':(data.get('Config',{}).get('Labels') or {}).get('org.georesearch.dependency-key')}

class DependencyManager:
    def __init__(self,base,base_id,approved,run):
        self.base=base
        self.base_id=base_id
        self.approved=set(validate_profiles(approved))
        self.run=Path(run)
        self.active=set()
        self.image=base_id
        self.records=[]
    def ensure(self,needed,notify=lambda *_:None):
        needed=set(needed)
        denied=needed-self.approved
        if denied:
            raise DependencyApprovalRequired('Additional packages required: '+', '.join(sorted(denied))+'. Approve the dependency profile in the UI and start a new run.')
        target=self.active|needed
        if target==self.active:return self.image
        profiles=sorted(target); key=recipe_key(self.base_id,profiles)
        tag='geo-dynamic-deps:'+key[:24]
        log=self.run/('dependencies_'+key[:12]+'.log')
        notify(profiles)
        try:
            base=inspect_image(self.base)
            if not base or base['id']!=self.base_id: raise DependencyBuildError('Base Docker image changed during execution. Start a new run.')
            cached=inspect_image(tag)
            if cached and cached.get('label')==key:
                log.write_text('Reused compatible dependency image.\n',encoding='utf-8')
                reused=True
            else:
                reused=False
                with tempfile.TemporaryDirectory(prefix='geo-deps-') as tmp:
                    context=Path(tmp)
                    (context/'Dockerfile').write_text(dockerfile(self.base,self.base_id,profiles),encoding='utf-8')
                    with log.open('wb') as f:
                        proc=subprocess.run(['docker','build','--pull=false','--network=default','-t',tag,'-f',str(context/'Dockerfile'),str(context)],stdout=f,stderr=subprocess.STDOUT,timeout=1800)
                    if proc.returncode:
                        tail=log.read_bytes()[-2000:].decode('utf-8','replace')
                        raise DependencyBuildError('Dependency image build failed: '+tail)
                cached=inspect_image(tag)
                if not cached or cached.get('label')!=key:
                    raise DependencyBuildError('Dependency image identity check failed')
            self.active=target
            self.image=cached['id']
            # Record resolved Python transitive versions; no user inputs mounted.
            manifest=self.run/('dependencies_'+key[:12]+'_pip_freeze.txt')
            with manifest.open('wb') as f:
                p=subprocess.run(['docker','run','--rm','--network','none','--read-only','--cap-drop','ALL','--security-opt','no-new-privileges','--user','65534:65534',self.image,'/opt/geo/bin/python','-m','pip','freeze'],stdout=f,stderr=subprocess.STDOUT,timeout=120)
            r_manifest=None
            if any(PROFILES[k]['r'] for k in profiles):
                record_path=self.run/('dependencies_'+key[:12]+'_r_versions.tsv')
                code='write.table(installed.packages()[,c("Package","Version")],file="",sep="\\t",quote=FALSE,row.names=FALSE)'
                with record_path.open('wb') as f:
                    rproc=subprocess.run(['docker','run','--rm','--network','none','--read-only','--cap-drop','ALL','--security-opt','no-new-privileges','--user','65534:65534',self.image,'Rscript','-e',code],stdout=f,stderr=subprocess.STDOUT,timeout=120)
                if rproc.returncode==0:r_manifest=record_path.name
            self.records.append({'profiles':profiles,'image_id':self.image,'image_tag':tag,'reused':reused,'log':log.name,'pip_freeze':manifest.name if p.returncode==0 else None,
                                 'r_versions':r_manifest,'requested_python':[x for k in profiles for x in PROFILES[k]['python']],
                                 'requested_r':[x for k in profiles for x in PROFILES[k]['r']]})
            return self.image
        except (OSError,subprocess.TimeoutExpired,ValueError,KeyError) as e:
            if isinstance(e,DependencyBuildError): raise
            raise DependencyBuildError('Dependency preparation failed: '+str(e)[:500]) from e
