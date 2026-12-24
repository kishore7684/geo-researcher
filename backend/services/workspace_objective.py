"""Admission routing for bulk and ambiguous differential-expression objectives."""
import re
from backend.services.verified_deseq2 import PREFIX
from backend.services.count_qc_contract import requested as count_qc_requested
from backend.services.agent_runtime import requested as agent_requested

def route(objective):
    text=objective.strip()
    if count_qc_requested(text):
        return {'kind':'validated_count_qc','blocked':False,'message':'Explicit descriptive count QC with independent arithmetic audit.'}
    # The engine recognizes the exact trusted prefix. Do not interpret a vague contrast.
    if text.startswith(PREFIX):
        return {'kind':'verified_deseq2','blocked':False,'message':'Explicit reviewed DESeq2 contrast.'}
    de=bool(re.search(r'\bdeseq2?\b',text,re.I))
    edge=bool(re.search(r'\bedge[\s_-]?r\b',text,re.I))
    # A plain-language DE request should not silently enter generic code generation.
    differential=bool(re.search(r'\bdifferential(?:ly)?[\s-]+(?:gene[\s-]+)?express(?:ion|ed)\b|\bDEGs?\b|\b(?:identify|find|detect)[\s-]+(?:significant[\s-]+)?(?:up[\s-]*regulated|down[\s-]*regulated)[\s-]+genes\b',text,re.I))
    other_modality=bool(re.search(r'\b(?:single[\s-]*cell|scRNA[\s-]*seq|microarray|methylation|proteom(?:ics|e)|spatial[\s-]+transcriptomics)\b',text,re.I))
    bulk_de=differential and not other_modality
    gsea=bool(re.search(r'\bgsea(?:py)?\b|\bgene set enrichment analysis\b',text,re.I))
    if edge or ((de or bulk_de) and gsea):
        return {'kind':'unsupported_combination','blocked':True,'message':'The general objective cannot run this bulk method request reliably. Inspect and save a reviewed count selection, then queue a DESeq2 contrast explicitly. edgeR and GSEA are not included in that job; they require separate validated workflows and GSEA needs a suitable gene-set reference.'}
    if de or bulk_de:
        return {'kind':'review_required','blocked':True,'message':'Use Review RNA-seq counts and experimental design, save the reviewed sample mapping, and queue a reviewed DESeq2 contrast. Sample column names do not need a raw suffix. For a different assay (e.g. microarray or single-cell), specify the assay and appropriate method in the objective.'}
    if agent_requested(text):
        return {'kind':'agent','blocked':False,'message':'Flexible research plan and bounded self-repair. Review every generated result.'}
    # Standalone enrichment may be a legitimate custom workflow with ranked input.
    return {'kind':'general','blocked':False,'message':'General dynamic objective; review its generated code and outputs.'}

def submit(store,owner,pid,profiles,resource,rate,previous=None):
    # Use exactly the objective that will be frozen, including for old retries.
    with store.lock:
        p=store.project(owner,pid)
        objective=p['objective']
        if previous:
            old=store.job(owner,previous)
            if old['project']!=pid:raise ValueError('Job does not belong to this project')
            objective=old['objective']
        info=route(objective)
        if info['blocked']:
            suffix=' A retry preserves the old objective; create a new reviewed contrast job instead.' if previous else ''
            raise ValueError(info['message']+suffix)
        if info['kind']=='verified_deseq2' and not previous:
            from backend.services.workspace_count_review import current_review, MANIFEST
            from backend.services.verified_deseq2 import contrast_for
            source=store.project_dir(owner,pid)
            if (source/MANIFEST).exists():
                review=current_review(source)
                if not review:raise ValueError('Save a valid reviewed count selection.')
                contrast_for(objective,review['rows'])
        return store.submit(owner,pid,profiles,resource,rate,previous)
