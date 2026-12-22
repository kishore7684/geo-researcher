"""Bounded artifact evidence and narrow deterministic repairs for generated scripts.

Does not infer biological design or change numerical analysis. Never executes
file contents on the host. The normal container and output checks still apply.
"""
import ast
import csv
import io
import json
import re
import tokenize
from itertools import zip_longest
from pathlib import Path

HEADER_BYTES=65536
HEADER_FIELDS=24
MAX_PASSTHROUGH_BYTES=8*1024*1024
MAX_PASSTHROUGH_ROWS=100000
SAFE_MODULES={'json','csv','math','statistics','pathlib','collections','re','gzip'}

def artifact_schema(path):
    """Observed first record / JSON keys, not guessed meanings or units."""
    path=Path(path)
    suffix=path.suffix.lower()
    if suffix not in ('.csv','.tsv','.tab','.json'):
        return None
    try:
        with path.open('rb') as f: raw=f.read(HEADER_BYTES+1)
        complete=len(raw)<=HEADER_BYTES
        if suffix=='.json':
            if not complete:return {'format':'json','note':'Too large for bounded key inspection'}
            data=json.loads(raw.decode('utf-8-sig'))
            if isinstance(data,dict):
                keys=list(data)
                return {'format':'json object','keys':[k[:80] for k in keys[:HEADER_FIELDS]],'keys_truncated':len(keys)>HEADER_FIELDS or any(len(k)>80 for k in keys)}
            return {'format':'json '+type(data).__name__}
        text=raw[:HEADER_BYTES].decode('utf-8-sig')
        if not complete and '\n' not in text:
            return {'format':'delimited text','note':'First record exceeds inspection limit'}
        delimiter=',' if suffix=='.csv' else '\t'
        # Only report actual delimiter evidence, never rename any field.
        first_line=text.splitlines()[0] if text.splitlines() else ''
        if '\t' in first_line and ',' not in first_line:delimiter='\t'
        elif ',' in first_line and '\t' not in first_line:delimiter=','
        reader=csv.reader(io.StringIO(text,newline=''),delimiter=delimiter,strict=True)
        header=next(reader,[])
        if not header:return None
        return {'format':'delimited text','delimiter':delimiter,'header':[v[:80] for v in header[:HEADER_FIELDS]],
                'header_count':len(header),'header_truncated':len(header)>HEADER_FIELDS or any(len(v)>80 for v in header),
                'duplicate_header':len(header)!=len(set(header))}
    except (OSError,UnicodeError,ValueError,csv.Error,StopIteration):
        return {'format':suffix.lstrip('.'),'note':'Could not inspect schema safely'}

def compact_handoff(previous):
    """Most recent stage first; headers/keys only, no arbitrary result text."""
    result=[]
    for step in reversed(previous):
        if not isinstance(step,dict):continue
        for a in step.get('artifacts',[]):
            if not isinstance(a,dict) or not a.get('schema') or not a.get('name') or not step.get('stage'):continue
            result.append({'file':f"/previous/{step['stage']}/{a['name']}",**a['schema']})
            if len(result)>=5:return result
    return result

def repair_missing_stdlib_imports(code):
    """Insert a known stdlib import only for a clearly unbound module name.

    Conservatively skip any name bound anywhere in the AST (including
    aliases, arguments, assignments, class/function names, pattern captures).
    This is a limited syntactic correction, not a general undefined-name solver.
    """
    tree=ast.parse(code)
    bound=set()
    for node in ast.walk(tree):
        if isinstance(node,ast.Name) and isinstance(node.ctx,(ast.Store,ast.Del)):bound.add(node.id)
        elif isinstance(node,ast.arg):bound.add(node.arg)
        elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)):bound.add(node.name)
        elif isinstance(node,ast.Import):
            bound.update(a.asname or a.name.split('.')[0] for a in node.names)
        elif isinstance(node,ast.ImportFrom):
            if any(a.name=='*' for a in node.names):return code,[]
            bound.update(a.asname or a.name for a in node.names)
        elif isinstance(node,ast.ExceptHandler) and node.name:bound.add(node.name)
        elif isinstance(node,(ast.MatchAs,ast.MatchStar)) and node.name:bound.add(node.name)
        elif isinstance(node,ast.MatchMapping) and node.rest:bound.add(node.rest)
    used={n.value.id for n in ast.walk(tree) if isinstance(n,ast.Attribute) and isinstance(n.value,ast.Name)}
    names=sorted((used & SAFE_MODULES)-bound)
    if not names:return code,[]
    # Preserve leading docstring and __future__ directives as required by Python.
    insert=0
    body=tree.body
    if body and isinstance(body[0],ast.Expr) and isinstance(body[0].value,ast.Constant) and isinstance(body[0].value.value,str):
        insert=body[0].end_lineno
        body=body[1:]
    for stmt in body:
        if isinstance(stmt,ast.ImportFrom) and stmt.module=='__future__':insert=stmt.end_lineno
        else:break
    lines=code.splitlines(keepends=True)
    # Keep a shebang / encoding declaration on the first two lines.
    if insert==0:
        if lines and lines[0].startswith('#!'):insert=1
        for i,line in enumerate(lines[:2]):
            if re.match(r'^\s*#.*coding[:=]\s*[-\w.]+',line):insert=max(insert,i+1)
    if insert and not lines[insert-1].endswith(('\n','\r')):lines[insert-1]+='\n'
    lines[insert:insert]=['import '+n+'\n' for n in names]
    repaired=''.join(lines)
    compile(repaired,'<generated>','exec')
    return repaired,names

def repair_numpy_json_scalars(code):
    """Add a numeric-only default encoder to unambiguous stdlib JSON calls.

    Preserve the generated computation, existing custom encoders and original
    source/comments. Only direct calls on a single top-level json module import
    qualify; skip rebinding, wildcard imports and dynamic keyword arguments.
    The callback executes in the existing isolated analysis container.
    """
    if '\r' in code or any(c in code for c in ('\v','\f','\x1c','\x1d','\x1e')):return code,0
    tree=ast.parse(code)
    helper='_geo_encode_numpy_scalar'
    nodes=list(ast.walk(tree))
    # Avoid changing scripts with existing names or potentially ambiguous imports.
    if any(isinstance(n,ast.ImportFrom) and any(a.name=='*' for a in n.names) for n in nodes):
        return code,0
    if re.search(r'\b'+helper+r'\b',code):return code,0
    imports=[(n,a) for n in tree.body if isinstance(n,ast.Import)
             for a in n.names if a.name=='json']
    if len(imports)!=1:return code,0
    owner,alias=imports[0];name=alias.asname or 'json'
    parents={child:parent for parent in nodes for child in ast.iter_child_nodes(parent)}
    for n in nodes:
        if isinstance(n,ast.Name) and n.id==name:
            # A module passed around, rebound or mutated is not unambiguous.
            parent=parents.get(n)
            if not (isinstance(n.ctx,ast.Load) and isinstance(parent,ast.Attribute)
                    and isinstance(parent.ctx,ast.Load)):return code,0
        elif isinstance(n,ast.arg) and n.arg==name:return code,0
        elif isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef,ast.ExceptHandler,ast.MatchAs,ast.MatchStar)) and n.name==name:return code,0
        elif isinstance(n,ast.MatchMapping) and n.rest==name:return code,0
        elif isinstance(n,(ast.Import,ast.ImportFrom)):
            if any((a.asname or a.name.split('.')[0])==name and not (n is owner and a is alias) for a in n.names):return code,0
        elif hasattr(ast,'TypeAlias') and isinstance(n,ast.TypeAlias) and getattr(n.name,'id',None)==name:return code,0
        elif isinstance(n,(ast.Global,ast.Nonlocal)) and name in n.names:return code,0
        elif type(n).__name__ in ('TypeVar','ParamSpec','TypeVarTuple') and n.name==name:return code,0
    calls=[n for n in nodes if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute)
           and isinstance(n.func.value,ast.Name) and n.func.value.id==name
           and n.func.attr in ('dump','dumps')
           and not any(isinstance(a,ast.Starred) for a in n.args)
           and not any(k.arg in (None,'default','cls') for k in n.keywords)
           and (n.args or n.keywords)]
    if not calls:return code,0
    # AST positions count UTF-8 bytes. Insert at the final closing parenthesis
    # without reformatting code or disturbing trailing commas/comments.
    raw=code.encode('utf-8')
    starts=[0]
    for line in raw.splitlines(keepends=True):starts.append(starts[-1]+len(line))
    edits=[]
    for n in calls:
        segment=ast.get_source_segment(code,n)
        try:
            tokens=[t for t in tokenize.generate_tokens(io.StringIO(segment).readline)
                    if t.type not in (tokenize.NL,tokenize.NEWLINE,tokenize.COMMENT,tokenize.INDENT,tokenize.DEDENT,tokenize.ENDMARKER)]
        except (tokenize.TokenError,IndentationError):return code,0
        if len(tokens)<2 or tokens[-1].string!=')':return code,0
        offset=starts[n.end_lineno-1]+n.end_col_offset-1
        if raw[offset:offset+1]!=b')':return code,0
        prefix='' if tokens[-2].string==',' else ', '
        edits.append((offset,(prefix+'default='+helper).encode('utf-8')))
    for offset,replacement in sorted(edits,reverse=True):
        raw=raw[:offset]+replacement+raw[offset:]
    # Preserve docstrings, future imports, shebang and coding cookies.
    insert=0
    body=tree.body
    if ast.get_docstring(tree,clean=False) is not None:
        insert=body[0].end_lineno;body=body[1:]
    for stmt in body:
        if isinstance(stmt,ast.ImportFrom) and stmt.module=='__future__':insert=stmt.end_lineno
        else:break
    if not insert:
        lines=code.splitlines()
        if lines and lines[0].startswith('#!'):insert=1
        for i,line in enumerate(lines[:2]):
            if re.match(r'^\s*#.*coding[:=]\s*[-\w.]+',line):insert=max(insert,i+1)
    offset=starts[insert]
    # Only native-exact numerical scalars are accepted. No string coercion,
    # array conversion, rounding, custom-object .item() or precision loss.
    definition=("\ndef "+helper+"(value):\n"
                "    import builtins as _b\n"
                "    import numpy as _np\n"
                "    if _b.isinstance(value, (_np.integer, _np.floating, _np.bool_)):\n"
                "        native = value.item()\n"
                "        if _b.type(native) in (_b.int, _b.float, _b.bool):\n"
                "            return native\n"
                "    raise _b.TypeError('Object of type ' + _b.type(value).__name__ + ' is not JSON serializable')\n\n")
    # If a docstring/future import shares its line with a call, don't risk
    # inserting the definition after the call. Leave such code untouched.
    if any(at<offset for at,_ in edits):return code,0
    repaired=(raw[:offset]+definition.encode('utf-8')+raw[offset:]).decode('utf-8')
    try:compile(repaired,'<generated>','exec')
    except SyntaxError:return code,0
    return repaired,len(calls)

def current_stage_objective(objective,stage):
    """Extract a clearly labeled stage for emphasis, retaining the whole goal."""
    matches=list(re.finditer(r'(?:^|[.\n]\s*)(Preprocess|Analysis|Report):\s*',objective,re.I))
    if [m.group(1).lower() for m in matches]!=['preprocess','analysis','report']:return ''
    for i,m in enumerate(matches):
        if m.group(1).lower()==stage:
            end=matches[i+1].start()+1 if i+1<len(matches) else len(objective)
            return objective[m.end():end].strip()
    return ''

# Deliberately narrow: only an explicit "read ... and save the table as ..."
# stage request, no scientific transformations, and a small flat table.
_PASSTHROUGH=re.compile(
    r'(?:^|[.\n]\s*)Preprocess:\s*read\s+/inputs/([A-Za-z0-9_. -]+?\.(?:csv|tsv))\s+and\s+save\s+the\s+table(?:\s+unchanged)?\s+as\s+/work/([A-Za-z0-9_. -]+?\.(?:csv|tsv))\s*\.',re.I)

def passthrough_spec(objective):
    matches=_PASSTHROUGH.findall(objective)
    return matches[0] if len(matches)==1 else None

def validate_passthrough(objective,inputs,out):
    """Enforce explicit small-table pass-through; do not rewrite any data."""
    spec=passthrough_spec(objective)
    if not spec:return
    source=Path(inputs)/spec[0];target=Path(out)/spec[1]
    if not source.is_file() or source.is_symlink():raise ValueError('Explicit preprocessing input file not found: '+spec[0])
    if not target.is_file() or target.is_symlink():raise ValueError('Explicit preprocessing output file missing: '+spec[1])
    if source.stat().st_size>MAX_PASSTHROUGH_BYTES or target.stat().st_size>MAX_PASSTHROUGH_BYTES:
        # Do not impose small-file checks on large research matrices.
        return
    def rows(f,p):return csv.reader(f,delimiter=',' if p.suffix.lower()=='.csv' else '\t',strict=True)
    sentinel=object()
    try:
        with source.open(encoding='utf-8-sig',newline='') as a,target.open(encoding='utf-8-sig',newline='') as b:
            for i,(x,y) in enumerate(zip_longest(rows(a,source),rows(b,target),fillvalue=sentinel),1):
                if i>MAX_PASSTHROUGH_ROWS:return
                if x!=y:
                    if i==1:
                        observed=lambda v:repr([str(c)[:80] for c in v[:HEADER_FIELDS]]) if isinstance(v,list) else 'missing'
                        raise ValueError('Explicit table pass-through must preserve column names and order. Expected '+observed(x)+'; observed '+observed(y)+'. Read original CSV/TSV with its header and save without adding an index, renaming or dropping columns.')
                    raise ValueError(f'Explicit table pass-through changed data at row {i}; keep all original rows and values unchanged.')
    except (UnicodeError,csv.Error) as e:
        raise ValueError('Explicit pass-through output is not a valid matching text table: '+str(e)) from e

def runtime_refusal(reason,feedback):
    """Retry refusal based on actual prior script failure, not scientific blocks."""
    if not re.search(r'Script exit \d+:',feedback):return False
    if re.search(r'biological replicate|independen|confound|experimental design|sample metadata|sample group|contrast|not enough samples|insufficient samples|paired|batch|provenance|raw counts',reason,re.I):
        return False
    names=('KeyError','NameError','AttributeError','TypeError','IndexError','ValueError','FileNotFoundError','ModuleNotFoundError')
    return any(re.search(r'\b'+n+r'\b',reason) and re.search(r'\b'+n+r'\b',feedback) for n in names)

def contradicted_column_absence(reason,previous):
    """Only retry a specific KeyError if one unambiguous prepared table has the column."""
    if re.search(r'biological replicate|independen|confound|experimental design|sample metadata|sample group|contrast|not enough samples|insufficient samples|paired|batch|provenance|raw counts',reason,re.I):
        return False
    match=re.search(r"\bKeyError:\s*['\"]([^'\"]{1,80})['\"]",reason)
    if not match:return False
    # Do not infer which file a model meant when more than one table exists.
    tables=[a['schema'] for step in previous if step.get('stage')=='preprocess'
            for a in step.get('artifacts',[]) if a.get('schema',{}).get('format')=='delimited text']
    if len(tables)!=1:return False
    schema=tables[0]
    return bool(not schema.get('header_truncated') and not schema.get('duplicate_header') and match.group(1) in schema.get('header',[]))
