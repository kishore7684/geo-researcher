"""Deterministic self-contained HTML from allowlisted completed artifacts only."""
import base64
import csv
import gzip
import hashlib
import html
import io
import json
import math
from datetime import datetime,timezone
from pathlib import Path

MAX_TOTAL=256*1024*1024
MAX_ARTIFACT=64*1024*1024
MAX_TABLE_CHARS=128*1024*1024
MAX_IMAGE=3*1024*1024
MAX_IMAGES_TOTAL=12*1024*1024
MAX_REPORT=24*1024*1024
MAX_ROWS=1_000_000
E=lambda x:html.escape(str(x),quote=True)

def compact(value,limit=16000):
    return json.dumps(value,ensure_ascii=False,indent=2,default=str)[:limit]

def text_box(value):
    return '<pre>'+E(value)+'</pre>'

def table(headers,rows):
    return '<div class="table"><table><thead><tr>'+''.join('<th>'+E(c)+'</th>' for c in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+E(str(c)[:250])+'</td>' for c in row)+'</tr>' for row in rows)+'</tbody></table></div>'

def finite(v):
    try:n=float(v)
    except (ValueError,TypeError):return None
    return n if math.isfinite(n) else None

def tabular(raw,name):
    """Bounded decompressed reads, previews and descriptive metrics; invalid assays are not fabricated."""
    reader=io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(raw)) if name.endswith('.gz') else io.BytesIO(raw),encoding='utf-8-sig',newline='')
    chars=0;rows=0;sample=[];counts={};valid=hit=pos=neg=0;complete=True
    effect=None;kind=None;idcol=None;seen=set();bad=False
    try:
        header=reader.readline(65537)
        if len(header)>65536:raise ValueError('Oversized header')
        columns=next(csv.reader([header],delimiter='\t'))
        if len(columns)>1000 or len(set(columns))!=len(columns):raise ValueError('Unexpected header')
        if name=='deseq2_results.tsv':
            effect,kind,idcol='log2FoldChange','padj','gene_id'
        elif name=='differential_methylation.tsv.gz':
            effect,kind,idcol='delta_beta','p_adjusted','probe_id'
        if effect and not {effect,kind,idcol}.issubset(columns):raise ValueError('Required result columns missing')
        while True:
            line=reader.readline(1024*1024+1)
            if not line:break
            chars+=len(line)
            if len(line)>1024*1024 or chars>MAX_TABLE_CHARS or rows>=MAX_ROWS:complete=False;break
            row=next(csv.reader([line],delimiter='\t'))
            if len(row)!=len(columns):raise ValueError('Malformed row')
            rec=dict(zip(columns,row));rows+=1
            if len(sample)<8:sample.append(row[:10])
            if effect:
                ident=rec[idcol]
                if not ident or ident in seen:bad=True
                seen.add(ident)
                f=finite(rec[effect]);q=finite(rec[kind])
                if q is not None and not 0<=q<=1:bad=True
                if f is not None and q is not None and 0<=q<=1:
                    valid+=1
                    if q<.05 and abs(f)>=(1 if effect=='log2FoldChange' else .1):
                        hit+=1;pos+=int(f>0);neg+=int(f<0)
            elif name in ('cluster_assignments.tsv','cell_embeddings.tsv'):
                labels=[c for c in columns if c=='cluster' or c.endswith('_cluster')]
                for col in labels:
                    d=counts.setdefault(col,{})
                    if len(d)<200 or rec[col] in d:d[rec[col]]=d.get(rec[col],0)+1
                    else:bad=True
        if not complete:return '<p>Preview only: report scan limit reached; full metrics withheld.</p>'+table(columns[:10],sample)
        if bad:return '<p>Invalid or oversized summary categories/identifiers; numerical totals withheld.</p>'+table(columns[:10],sample)
        desc=f'<p>{rows:,} rows in saved table. Preview: first {len(sample)} rows, up to 10 columns.</p>'
        if effect:
            threshold='|log2 fold change| ≥ 1' if effect=='log2FoldChange' else '|delta beta| ≥ 0.1'
            desc+=table(['Finite effect and FDR','Selected (FDR < 0.05; '+threshold+')','Positive effect','Negative effect'],[[valid,hit,pos,neg]])
            desc+='<p>Fixed descriptive report thresholds; no p-values recomputed and no independent scientific validation.</p>'
        for c,d in counts.items():
            desc+='<h4>'+E(c)+' · cell counts</h4>'+table(['Label','Cells'],sorted(d.items()))
        return desc+table(columns[:10],sample)
    finally:reader.close()

def read_artifact(p):
    if p.stat().st_size>MAX_ARTIFACT:raise ValueError('Artifact exceeds report limit')
    with p.open('rb') as f:
        data=f.read(MAX_ARTIFACT+1)
    if not 0<len(data)<=MAX_ARTIFACT:raise ValueError('Invalid artifact size')
    return data

def render(family,rid,accession,objective,provenance,sections):
    """sections = list of (label, metadata, [(display filename, verified Path)])."""
    body=[];manifest=[];total=images=0;omitted=[]
    for label,metadata,files in sections:
        body.append('<section><h2>'+E(label)+'</h2>')
        if metadata:body.append(text_box(compact(metadata)))
        for name,path in files:
            if path is None:
                omitted.append(label+'/'+name+': unavailable');continue
            size=path.stat().st_size
            if total+size>MAX_TOTAL:omitted.append(label+'/'+name+': aggregate report read limit');continue
            raw=read_artifact(path);total+=len(raw)
            manifest.append([label,name,len(raw),hashlib.sha256(raw).hexdigest()])
            if name.endswith('.h5ad'):continue # hash only; never embed expression matrices
            if name.endswith('.png'):
                if len(raw)>MAX_IMAGE or images+len(raw)>MAX_IMAGES_TOTAL or raw[:8]!=b'\x89PNG\r\n\x1a\n':
                    omitted.append(label+'/'+name+': image not embedded (size or format)');continue
                images+=len(raw)
                body.append('<figure><img alt="'+E(name)+'" src="data:image/png;base64,'+base64.b64encode(raw).decode('ascii')+'"><figcaption>'+E(name)+' · saved output</figcaption></figure>')
            elif name.endswith(('.tsv','.tsv.gz')):
                body.append('<h3>'+E(name)+'</h3>')
                try:body.append(tabular(raw,name))
                except (ValueError,UnicodeError,OSError,csv.Error) as exc:body.append('<p>Preview unavailable: '+E(str(exc)[:300])+'</p>')
            elif name.endswith(('.txt','.json')):
                body.append('<h3>'+E(name)+'</h3>'+text_box(raw[:16000].decode('utf-8',errors='replace'))+('<p>Text excerpt truncated; consult original artifact.</p>' if len(raw)>16000 else ''))
        body.append('</section>')
    if not manifest:raise ValueError('No available completed result artifacts')
    content='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'"><title>GEO Researcher | Scientific execution report</title><style>
@page{size:A4;margin:16mm}*{box-sizing:border-box}body{font:14px/1.55 system-ui,Arial,sans-serif;background:#f1f5f7;color:#20303a;margin:0}main{max-width:1050px;margin:26px auto;background:white;padding:36px}header{border-bottom:3px solid #147e80;padding-bottom:18px}h1{font-size:30px;line-height:1.2;margin:10px 0}h2{font-size:21px;border-bottom:1px solid #cbd5df;padding-bottom:6px;margin-top:34px}h3{font-size:16px;overflow-wrap:anywhere}p{margin:8px 0}.muted{color:#526773}.notice{padding:14px;background:#fff4dd;border-left:4px solid #b77919;margin:18px 0}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f1f5f7;padding:12px;font:12px/1.5 monospace}table{border-collapse:collapse;width:100%;font-size:11px}td,th{border-bottom:1px solid #d8e1e7;padding:7px;text-align:left;overflow-wrap:anywhere}th{background:#e8f2f2}.table{overflow-x:auto}figure{margin:20px 0;break-inside:avoid}img{max-width:100%;max-height:550px;object-fit:contain}figcaption{font-size:12px;color:#526773}section{margin-bottom:20px}@media print{body{background:white}main{padding:0;margin:0;max-width:none}header,h2,h3{break-after:avoid}tr{break-inside:avoid}img{max-height:175mm}pre{font-size:10px}table{font-size:9px}}
</style></head><body><main>'''
    content+='<header><p class="muted">GEO Researcher · Research use only</p><h1>'+E(accession)+' — Scientific execution report</h1><p>'+E(family)+' · Run '+E(rid)+'</p><p class="muted">Generated '+E(datetime.now(timezone.utc).isoformat())+'</p></header>'
    content+='<div class="notice"><strong>Executed results are not independently scientifically validated.</strong> This deterministic report summarizes saved artifacts. It is not a publication, clinical conclusion, independent replication or evidence of causation. Review sample design, preprocessing, software versions, thresholds and biological claims before use.</div>'
    content+='<h2>Research objective and provenance</h2><p>'+E(objective)+'</p>'+text_box(compact(provenance))+''.join(body)
    content+='<h2>Artifact integrity manifest</h2><p>SHA-256 of the exact saved bytes read for this report. Binary matrices are hashed but not embedded. Source tables and images remain in the run folder.</p>'+table(['Section','Artifact','Bytes','SHA-256'],manifest)
    if omitted:content+='<h2>Omitted artifacts</h2>'+text_box('\n'.join(omitted))
    content+='</main></body></html>'
    payload=content.encode('utf-8')
    if len(payload)>MAX_REPORT:raise ValueError('Report exceeds size limit; select fewer optional sections')
    return payload
