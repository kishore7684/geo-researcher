"""Owner-scoped, explicit count provenance review and contrast submission."""
import csv
import io
import json
import tempfile
import re
from pathlib import Path
from backend.services import input_review, workspace_store as ws
from backend.services.count_preparation import explicit_count_table, reviewed_design
from backend.services.data_explorer import explore_directory
from backend.services.dataset_inspector import regular
from backend.services.verified_deseq2 import PREFIX, contrast_for

META='sample_metadata.tsv'
MANIFEST=input_review.MANIFEST

def suggestion(sample):
    # A label hint only, never a donor or independence assertion.
    m=re.fullmatch(r'(?:[A-Za-z]+\d+_)?(.+?)_(?:rep)?\d+',sample,re.I)
    return m.group(1) if m else ''

def current_review(source,profile=None):
    if not (source/MANIFEST).is_file():return None
    if not (source/META).is_file() or not regular(source/META):raise ValueError('Missing or unsafe sample metadata')
    spec=input_review.staged_selection(source,profile if profile is not None else explore_directory(source))
    rows,reason=reviewed_design(source,spec)
    if reason:raise ValueError(reason)
    groups=input_review.validate_rows(rows,spec)
    return {'conditions':groups,'count_spec':spec,'rows':rows}

def inspect(store,owner,pid):
    with store.lock:
        source=store.project_dir(owner,pid)
        data=input_review.inspect(source)
        data['review']=None;data['review_error']=None
        if data['selection_exists']:
            try:data['review']=current_review(source)
            except (ValueError,OSError,KeyError,TypeError) as exc:data['review_error']=str(exc)[:500]
        data['condition_suggestions']={c:suggestion(c) for t in data['tables'] for c in t['integer_columns']}
        return data

def save(store,owner,pid,selection,rows,confirmed,overwrite,note):
    if confirmed is not True or not note.strip():raise ValueError('Review count provenance and experimental design and provide evidence.')
    if len(note)>2000:raise ValueError('Evidence note too long')
    with store.lock:
        source=store.project_dir(owner,pid)
        # Reinspect actual project files, never trust client-provided profile.
        if selection.get('file')==META:raise ValueError('Sample metadata is not a count matrix')
        spec=explicit_count_table(explore_directory(source),selection)
        groups=input_review.validate_rows(rows,spec)
        # Ensure contrasts are representable without ambiguous delimiter or unsafe labels.
        if any(not re.fullmatch(r'[\x20-\x7e]+',g) or g!=g.strip() or ' vs ' in g for g in groups):
            raise ValueError('Use printable ASCII condition labels with no outer spaces or " vs " delimiter.')
        path=source/spec['file']
        if not regular(path):raise ValueError('Unsafe selected file')
        original={}
        for name in (META,MANIFEST):
            p=source/name
            if p.is_symlink() or (p.exists() and not regular(p)):raise ValueError('Unsafe existing review file')
            if p.exists():
                if not overwrite:raise ValueError('Explicit replacement of existing review required')
                if p.stat().st_size>ws.MIB:raise ValueError('Existing review is too large; remove it first')
                original[name]=p.read_bytes()
        stream=io.StringIO(newline='')
        writer=csv.DictWriter(stream,fieldnames=input_review.FIELDS,delimiter='\t',lineterminator='\n')
        writer.writeheader();writer.writerows(rows);meta=stream.getvalue().encode('utf-8')
        import hashlib
        record=dict(selection,sha256=input_review.sha256(path),reviewed=True,evidence_note=note.strip(),metadata_sha256=hashlib.sha256(meta).hexdigest())
        raw=json.dumps(record,indent=2,ensure_ascii=False).encode('utf-8')
        incoming={META:meta,MANIFEST:raw}
        # Refuse overflow before replacing either file. No permanent backup files inside inputs.
        projected=len(list(source.iterdir()))+sum(n not in original for n in incoming)
        delta=sum(map(len,incoming.values()))-sum(map(len,original.values()))
        if projected>13 or ws.tree_size(source)+delta>ws.PROJECT_BYTES or ws.tree_size(store.owner_root(owner))+sum(map(len,incoming.values()))>ws.OWNER_BYTES:
            raise ValueError('Review would exceed account or project storage allowance')
        from backend.services.dataset_inspector import ALLOWED, MAX_FILES
        if sum(p.name.lower().endswith(ALLOWED) for p in source.iterdir() if p.name!=META)+1>MAX_FILES:
            raise ValueError('Review would exceed supported input file count')
        # Stage same-filesystem writes. If interrupted, hash validation fails closed.
        with tempfile.TemporaryDirectory(prefix='review-',dir=source.parent) as temp:
            folder=Path(temp)
            for n,b in incoming.items():(folder/n).write_bytes(b)
            replaced=[]
            try:
                for n in (META,MANIFEST):
                    (folder/n).replace(source/n);replaced.append(n)
            except OSError:
                for n in replaced:
                    if n in original:
                        (folder/n).write_bytes(original[n]);(folder/n).replace(source/n)
                    else:(source/n).unlink(missing_ok=True)
                raise
        return {'conditions':groups,'count_spec':spec,'rows':rows}

def queue(store,owner,pid,treatment,control,profiles,resource,rate):
    with store.lock:
        source=store.project_dir(owner,pid)
        review=current_review(source)
        if not review:raise ValueError('Save a reviewed count selection first')
        objective=PREFIX+treatment+' vs '+control
        contrast_for(objective,review['rows'])
        # Objective is per-job, not a mutation of the project's saved research question.
        return store.submit(owner,pid,profiles,resource,rate,objective_override=objective)
