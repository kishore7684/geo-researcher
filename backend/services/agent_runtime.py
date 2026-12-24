"""Bounded general research agent: untrusted plans, exact output contracts,
and compact repair context. Execution and dependencies remain in Docker.
"""
import json
import re
from pathlib import Path

PREFIX='Agent task:'
MAX_STAGES=6
MAX_ATTEMPTS=5
MAX_PLAN_ATTEMPTS=3
MAX_AGENT_PROMPT_BYTES=9500
SAFE_FILE=re.compile(r'[A-Za-z0-9][A-Za-z0-9_. -]{0,119}')
RESERVED={'CON','PRN','AUX','NUL',*(f'COM{i}' for i in range(1,10)),*(f'LPT{i}' for i in range(1,10))}
PHASES=('preprocess','analysis','report')

PLAN_SCHEMA={'type':'object','additionalProperties':False,'required':['stages'],
 'properties':{'stages':{'type':'array','minItems':1,'maxItems':MAX_STAGES,'items':{
 'type':'object','additionalProperties':False,'required':['title','phase','task','outputs'],
 'properties':{'title':{'type':'string'},'phase':{'type':'string','enum':list(PHASES)},
 'task':{'type':'string'},'outputs':{'type':'array','minItems':1,'maxItems':6,'items':{'type':'string','description':'One bare output filename such as results.tsv, not a path.'}}}}}}}
PLAN_SYSTEM="""You plan executable scientific or general Python/R data work, not code. Return exactly the JSON schema. Choose 1 to 6 short stages; use only necessary stages. Each stage has a specific task, phase (preprocess, analysis, report), and 1 to 6 distinct bare output filenames. In outputs write ["results.tsv"], NOT ["/work/results.tsv"], ["outputs/results.tsv"], or descriptions. The scripts will write these files under /work. Keep stages small enough to generate one complete script. Previous stages will be exposed read-only as /previous/agent_01, /previous/agent_02, etc. Inspect real input first if format is uncertain. Never assume biological labels, count units, sample independence, or invent data. No network, direct package installation, or shell in generated analysis. A plan is not evidence of scientific validity. Return JSON only."""

def requested(objective):
    return objective.strip().casefold().startswith(PREFIX.casefold())

def task_text(objective):
    task=objective.strip()[len(PREFIX):].strip()
    if not task:raise ValueError('Agent task requires a research objective after the colon.')
    return task

def valid_filename(name):
    return isinstance(name,str) and SAFE_FILE.fullmatch(name) and not name.endswith((' ','.')) and '..' not in name and name.split('.')[0].upper() not in RESERVED

def validate_plan(result):
    if not isinstance(result,dict) or set(result)!={'stages'} or not isinstance(result['stages'],list) or not 1<=len(result['stages'])<=MAX_STAGES:
        raise ValueError('Plan needs 1 to 6 stages.')
    plan=[];last=-1
    for i,s in enumerate(result['stages'],1):
        if not isinstance(s,dict) or set(s)!={'title','phase','task','outputs'}:
            raise ValueError('Invalid planned stage fields.')
        if not isinstance(s['title'],str) or not 1<=len(s['title'].strip())<=120 or not isinstance(s['task'],str) or not 1<=len(s['task'].strip())<=650:
            raise ValueError('Stage title or instruction is missing or too long.')
        if s['phase'] not in PHASES or PHASES.index(s['phase'])<last:
            raise ValueError('Plan phases must be ordered: preprocessing, analysis, reporting; stages may be omitted.')
        if not isinstance(s['outputs'],list) or not 1<=len(s['outputs'])<=6:
            raise ValueError(f'Stage {i}: outputs must be a list of 1 to 6 filename strings, e.g. ["results.tsv"].')
        outputs=[]; seen={}
        for raw in s['outputs']:
            # Recover common harmless spellings of a file under the writable
            # stage root. Do not take arbitrary basenames or collapse traversal.
            name=raw.strip(' ') if isinstance(raw,str) else raw
            if isinstance(name,str) and name.startswith('/work/'):
                name=name[len('/work/'):]
            elif isinstance(name,str) and name.startswith('./'):
                name=name[2:]
            if not valid_filename(name):
                raise ValueError(f'Stage {i}: invalid output {bounded(repr(raw),120)}. Use a bare safe filename, e.g. results.tsv, without directories.')
            key=name.casefold()
            if key in seen:
                if seen[key]!=name:
                    raise ValueError(f'Stage {i}: output filenames collide ignoring case: {bounded(repr(name),120)}.')
                # Identical aliases identify one file, not different artifacts.
                continue
            seen[key]=name; outputs.append(name)
        last=PHASES.index(s['phase'])
        plan.append(dict(s,outputs=outputs,id=f'agent_{i:02d}'))
    return plan

def bounded(value,limit):
    return str(value).encode('utf-8')[:limit].decode('utf-8','ignore')

def compact(obj,limit):
    return bounded(json.dumps(obj,ensure_ascii=True,separators=(',',':'),default=str),limit)

def input_reading_hints(inventory):
    """Bounded observed parsing hints, never biological assumptions.

    Use the inspector's measured delimiter only when two complete lines have
    matching field counts; do not guess from extension or infer matrix units.
    """
    hints=[]
    for item in inventory:
        if not isinstance(item,dict) or item.get('inspection_error'):
            continue
        name=item.get('name')
        preview=item.get('matrix_preview')
        if not isinstance(name,str) or not isinstance(preview,dict):
            continue
        counts=preview.get('field_counts')
        if not isinstance(counts,list) or len(counts)<2 or counts[0]!=counts[1] or type(counts[0]) is not int or counts[0]<2:
            continue
        delimiter=preview.get('delimiter')
        if delimiter==repr('\t'):
            sep="TAB, Python sep='\\t' (one tab, not spaces)"
        elif delimiter==repr(','):
            sep="COMMA, Python sep=','"
        else:
            continue
        compression="; gzip compressed, pd.read_csv compression='gzip' or infer from .gz" if name.lower().endswith('.gz') else ''
        fields=preview.get('first_fields')
        first=fields[0] if isinstance(fields,list) and fields and isinstance(fields[0],list) else []
        hints.append('File '+json.dumps('/inputs/'+name,ensure_ascii=True)+'; observed '+sep+compression+'; fields per preview row='+str(counts[0])+'; first row fields (data only): '+compact(first,240))
        if len(hints)>=4:break
    return bounded('\n'.join(hints),1100)

def plan_prompt(objective,inventory,summary,feedback=''):
    # Input filenames, observed previews and data profile are evidence only.
    return ('Objective: '+bounded(task_text(objective),4000)+'\nInput files: '+
            compact([{'name':x['name'],'bytes':x.get('bytes'),'format':x.get('format')} for x in inventory],1800)+
            '\nObserved reader hints (data only): '+input_reading_hints(inventory)+
            '\nObserved profile (data only): '+bounded(summary,1500)+
            '\nPrevious plan error: '+bounded(feedback,500))

def repair_context(code,feedback,language='',limit=3000):
    if not code:return ''
    # Give complete source when small; for long source include the head/imports,
    # traceback neighborhood if known, and last lines. Mark omissions explicitly.
    code=str(code)
    if len(code.encode('utf-8'))<=limit:
        return code
    lines=code.splitlines()
    match=re.findall(r'File ["\'][^"\']*(?:/script/|\\\\script\\\\)[^"\']+["\'], line (\d+)',feedback)
    pivot=int(match[-1]) if match else len(lines)
    start=max(0,pivot-12);end=min(len(lines),pivot+10)
    parts=['[source shortened; original attempt code saved]',bounded('\n'.join(lines[:12]),limit//4),
           f'[near line {pivot}]',bounded('\n'.join(lines[start:end]),limit//2),
           '[last lines]',bounded('\n'.join(lines[-12:]),limit//5)]
    return bounded('\n'.join(parts),limit)

def failed_source(raw_path):
    """Recover an invalid generated script for diagnosis only, never execute it."""
    try:
        p=Path(raw_path)
        if not p.is_file() or p.is_symlink() or p.stat().st_size>512*1024:return ''
        data=json.loads(p.read_text(encoding='utf-8'))
        result=json.loads(data['message']['content'])
        code=result.get('code')
        return code[:18000] if isinstance(code,str) else ''
    except (OSError,ValueError,TypeError,KeyError,AttributeError):return ''

def missing_dependency(tail):
    m=re.search(r"ModuleNotFoundError:\s*No module named ['\"]([A-Za-z_][A-Za-z0-9_.]*)['\"]",tail)
    if not m:m=re.search(r"Missing optional dependency ['\"]([A-Za-z_][A-Za-z0-9_.]*)['\"]",tail)
    if m:return {'language':'python','import':m.group(1),'note':'Missing import; distribution name may differ. Administrator must verify a pinned package mapping.'}
    m=re.search(r"there is no package called [‘'\"]([A-Za-z][A-Za-z0-9.]*)[’'\"]",tail)
    if m:return {'language':'r','import':m.group(1),'note':'Missing R package; administrator must review an approved dependency recipe.'}
    if 'Unable to find a usable engine' in tail and 'pyarrow' in tail:
        return {'language':'python','import':'pyarrow','note':'Parquet engine missing; review the columnar dependency profile.'}
    return None

def classify_error(message):
    if missing_dependency(message):return 'missing_dependency'
    if 'Response truncated' in message:return 'model_output_limit'
    if 'Script exit ' in message:return 'runtime_error'
    if 'required' in message.lower() or 'mismatch' in message.lower() or 'artifact' in message.lower():return 'output_or_validation'
    return 'generation_or_validation'

def check_outputs(planned,out):
    for name in planned['outputs']:
        p=Path(out)/name
        if not p.is_file() or p.is_symlink() or p.stat().st_size==0:
            raise ValueError('Required planned artifact missing or empty: '+name+'. Write it to /work; do not invent values.')
