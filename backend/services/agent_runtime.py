"""Bounded general research agent: untrusted plans, exact output contracts,
and compact repair context. Execution and dependencies remain in Docker.
"""
import json
import csv
import re
from pathlib import Path

PREFIX='Agent task:'
CONTRACT_PREFIX='Output contract: '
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

class ValidationMismatch(ValueError):
    """Trusted artifact validator detected an incorrect result.

    Message is a bounded repair hint, not the hidden reference values.
    Only server-side validators may raise this for numerical acceptance.
    """


def requested(objective):
    return objective.strip().casefold().startswith(PREFIX.casefold())

def _task_and_contract_text(objective):
    task=objective.strip()[len(PREFIX):].strip()
    lines=task.splitlines()
    indexes=[i for i,line in enumerate(lines) if line.startswith(CONTRACT_PREFIX)]
    if not indexes:
        if not task:raise ValueError('Agent task requires a research objective after the colon.')
        return task,None
    if indexes!=[len(lines)-1]:
        raise ValueError('Provide Output contract: <JSON> once, on the final line of an Agent task.')
    task='\n'.join(lines[:-1]).strip()
    if not task:raise ValueError('Agent task requires a research objective before the output contract.')
    return task,lines[-1][len(CONTRACT_PREFIX):]

def task_text(objective):
    return _task_and_contract_text(objective)[0]

def valid_filename(name):
    return isinstance(name,str) and SAFE_FILE.fullmatch(name) and not name.endswith((' ','.')) and '..' not in name and name.split('.')[0].upper() not in RESERVED

def parse_output_contract(objective):
    """Optional user-authoritative final artifact requirements; no scientific
    reference results or executable code. Without a contract retain old behavior."""
    _,raw=_task_and_contract_text(objective)
    if raw is None:return None
    if len(raw.encode('utf-8'))>4000:raise ValueError('Output contract exceeds 4000 bytes.')
    try:data=json.loads(raw)
    except (ValueError,TypeError) as exc:raise ValueError('Output contract must be valid JSON.') from exc
    if not isinstance(data,dict) or not {'files'}<=set(data)<={'files','mode'} or not isinstance(data['files'],list) or not 1<=len(data['files'])<=6:
        raise ValueError('Output contract requires files: a list of one to six objects.')
    if data.get('mode','planned') not in ('planned','single_script'):
        raise ValueError('Output contract mode must be planned or single_script.')
    seen=set()
    for file in data['files']:
        if not isinstance(file,dict) or not {'name'}<=set(file)<= {'name','table'} or not valid_filename(file.get('name')):
            raise ValueError('Output contract file needs a safe bare name and optional table.')
        name=file['name']
        if name.casefold() in seen:raise ValueError('Duplicate contract filename.')
        seen.add(name.casefold())
        if 'table' not in file:continue
        table=file['table']
        if not name.lower().endswith(('.tsv','.csv')) or not isinstance(table,dict) or not {'columns'}<=set(table)<= {'columns','rows','key','keys'}:
            raise ValueError('Table contract is supported for CSV/TSV with columns and optional rows, key, keys.')
        def labels(value,limit):
            return isinstance(value,list) and 1<=len(value)<=limit and all(isinstance(x,str) and 1<=len(x)<=200 and not any(ord(c)<32 for c in x) for x in value) and len(value)==len(set(value))
        if not labels(table['columns'],256):raise ValueError('Table contract columns must be distinct nonempty strings.')
        if 'rows' in table and (type(table['rows']) is not int or not 1<=table['rows']<=1_000_000):
            raise ValueError('Table contract rows must be a positive integer <= 1000000.')
        if ('key' in table)!=('keys' in table):raise ValueError('Provide both key and keys for exact row identifiers.')
        if 'keys' in table:
            if table['key'] not in table['columns'] or not labels(table['keys'],256):
                raise ValueError('Table contract key must be a declared column with distinct expected keys.')
            if 'rows' in table and table['rows']!=len(table['keys']):
                raise ValueError('Table contract row count disagrees with expected keys.')
    return data

def single_script_plan(contract):
    """An explicitly atomic objective needs no speculative intermediate names.
    The same sandbox, retries and final artifact validation still apply."""
    if not contract or contract.get('mode')!='single_script':
        raise ValueError('Single-script mode requires an explicit output contract.')
    return [{'id':'agent_01','title':'Execute complete objective','phase':'analysis',
             'task':'Execute the complete user objective in ONE script. Read actual inputs directly, validate prerequisites, perform every requested calculation, and save the required final artifacts. This is the only executable stage; no intermediate or later stages exist. Never fabricate results.',
             'outputs':[f['name'] for f in contract['files']],
             'output_contract':contract}]

def bind_output_contract(plan,contract):
    """The final stage output contract comes from the user, not the planner.
    Preserve original proposal for inspection. Do not change analysis algorithms."""
    if not contract:return plan
    result=[dict(stage) for stage in plan]
    final=result[-1]
    final['planner_outputs']=list(final['outputs'])
    final['outputs']=[f['name'] for f in contract['files']]
    final['output_contract']=contract
    return result

def check_final_contract(contract,out):
    """Verify shape and key identity before a stage is accepted. No numeric truth
    is inferred; benchmark/reference validation remains independent."""
    if not contract:return
    for spec in contract['files']:
        if 'table' not in spec:continue
        name=spec['name'];rule=spec['table'];p=Path(out)/name
        delim='\t' if name.lower().endswith('.tsv') else ','
        # A bounded output directory has already been checked by the engine.
        # Read incrementally; do not retain all result rows.
        try:
            with p.open('r',encoding='utf-8-sig',newline='') as f:
                reader=csv.reader(f,delimiter=delim,strict=True)
                header=next(reader,[])
                if header!=rule['columns']:
                    raise ValueError(f'Output contract {name}: exact header/order {compact(rule["columns"],280)} required; got {compact(header,280)}.')
                count=0;seen=set();duplicates=0;extra=0;examples=[]
                keys=set(rule.get('keys',[]));idx=header.index(rule['key']) if 'key' in rule else None
                for row in reader:
                    count+=1
                    if count>1_000_000:raise ValueError(f'Output contract {name}: too many rows to validate.')
                    if len(row)!=len(header):raise ValueError(f'Output contract {name}: row {count} has wrong column count.')
                    if idx is not None:
                        value=row[idx]
                        if value not in keys:
                            extra+=1
                            if len(examples)<4:examples.append(value[:80])
                        elif value in seen:duplicates+=1
                        else:seen.add(value)
                expected=rule.get('rows',len(keys) if idx is not None else None)
                if count==0:raise ValueError(f'Output contract {name}: table has no data rows.')
                if (expected is not None and count!=expected) or extra or duplicates or (idx is not None and seen!=keys):
                    details=f'expected {expected if expected is not None else "nonempty"} data rows; got {count}.'
                    if idx is not None:
                        details+=f' Key {rule["key"]}: {len(keys-seen)} missing, {extra} unexpected, {duplicates} duplicate. Expected keys {compact(rule["keys"],260)}; unexpected examples {compact(examples,120)}. Derive each output row from its actual corresponding input entity; do not truncate or relabel incorrect results.'
                    raise ValueError(f'Output contract {name}: '+details)
        except (OSError,UnicodeError,csv.Error) as exc:
            raise ValueError(f'Output contract {name}: unreadable table: {bounded(str(exc),240)}') from exc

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
    contract=parse_output_contract(objective)
    return ('Objective: '+bounded(task_text(objective),4000)+'\nUser-authoritative final outputs (if supplied): '+compact(contract,1200)+'\nInput files: '+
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
            observed=[f.name for f in Path(out).iterdir() if f.is_file() and not f.is_symlink() and f.stat().st_size>0]
            raise ValueError('Required planned artifact missing or empty: '+name+'. Actual nonempty output files: '+compact(observed[:12],280)+'. Write the required artifact to /work; do not invent values.')
