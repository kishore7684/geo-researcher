"""Local QA cases. All input data and accounts are synthetic; no production Store."""
import asyncio
import csv
import gzip
import io
import json
import math
import os
from pathlib import Path
import secrets
import sys
import time
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

def require(ok, message):
    if not ok:
        raise AssertionError(message)

def fixture():
    # Known direction of effects, with varying means and dispersions.
    import numpy as np
    rng=np.random.default_rng(41207)
    names=['sample_'+str(i) for i in range(1,7)]
    means=rng.uniform(60,900,400)
    # Symmetric large effects on a small subset; most genes unchanged.
    effects=np.ones(400);effects[:30]=5;effects[30:60]=0.2
    dispersion=rng.uniform(.025,.13,400)
    mu=means[:,None]*np.ones((400,6))
    mu[:,3:]*=effects[:,None]
    shape=(1/dispersion)[:,None]
    x=rng.negative_binomial(shape,shape/(shape+mu))
    s=io.StringIO(newline='')
    w=csv.writer(s,lineterminator='\n');w.writerow(['Gene']+names)
    for i,row in enumerate(x):w.writerow([f'gene_{i:04d}']+row.tolist())
    metadata=[dict(sample_id=n,condition='control' if i<3 else 'treated',
                   biological_unit='synthetic_unit_'+str(i+1)) for i,n in enumerate(names)]
    return gzip.compress(s.getvalue().encode()),names,metadata

async def exercise(case, folder, timeout):
    import httpx
    from backend import workspace_app as api
    from backend.services.workspace_store import Store, TERMINAL
    from backend.services.workspace_queue import Queue
    from backend.services import dynamic_executor as ex
    # Avoid the real application lifespan: it would open the actual account database.
    # The real router, store, authentication, queue and worker are used without mocks.
    store=Store(folder/'isolated_workspace')
    queue=Queue(store)
    api.app.state.store=store
    api.app.state.queue=queue
    os.environ['GEO_WORKSPACE_INVITE']=secrets.token_urlsafe(24)
    invite=os.environ['GEO_WORKSPACE_INVITE']
    creds={n:{'username':n,'password':secrets.token_urlsafe(24)} for n in ('qa_alice','qa_bobby')}
    async with httpx.AsyncClient(transport=httpx.ASGITransport(app=api.app,client=('127.0.0.1',44222)),base_url='http://localhost') as c:
        async def req(method,path,status=200,headers=None,**kwargs):
            r=await c.request(method,path,headers=headers,**kwargs)
            require(r.status_code==status, f'{method} {path}: expected {status}, got {r.status_code}: {r.text[:500]}')
            return r
        async def js(method,path,status=200,headers=None,**kwargs):
            return (await req(method,path,status,headers,**kwargs)).json()
        async def users():
            headers=[]
            for v in creds.values():
                await js('POST','/register',json=dict(v,invite=invite))
                login=await js('POST','/login',json=v)
                headers.append({'Authorization':'Bearer '+login['token']})
            return headers
        a,b=await users()
        await req('GET','/projects',401)
        await req('GET','/projects',403,headers={**a,'origin':'https://example.invalid'})
        obj='Perform differential gene expression analysis'
        if case=='dynamic':
            obj=('Synthetic arithmetic test only. Preprocess: read /inputs/numbers.csv and save the table as /work/prepared.csv. '
                 'Analysis: read /previous/preprocess/prepared.csv and compute the sum of the value column; save /work/sum.json with one numeric sum field. '
                 'Report: read /previous/analysis/sum.json and save /work/report.txt containing the sum. Use actual data, not guessed values.')
        p=await js('POST','/projects',headers=a,json={'title':'QA synthetic local project','objective':obj})
        pid=p['id'];base='/projects/'+pid
        require(p['accession']=='','Custom project without accession failed')
        require(await js('GET','/projects',headers=b)==[],'Cross-owner project listing leak')
        await req('GET',base+'/inputs',404,headers=b)
        if case=='dynamic':
            # A seeded, nonconstant input whose sum is not in the prompt.
            values=[13,7,29,5,11,2]
            raw=('label,value\n'+''.join(f'item{i},{v}\n' for i,v in enumerate(values))).encode()
            await req('PUT',base+'/inputs/numbers.csv',headers=a,content=raw)
            j=await js('POST',base+'/jobs',202,headers=a,json={'resource':'standard'})
        else:
            data,names,metadata=fixture()
            await req('PUT',base+'/inputs/counts.csv.gz',headers=a,content=data)
            await req('PUT',base+'/inputs/counts.csv.gz',400,headers=a,content=data)
            # Plain-language DE must not bypass review.
            await req('POST',base+'/jobs',400,headers=a,json={'resource':'small'})
            reviewed=await js('GET',base+'/count-review',headers=a)
            table=next(t for t in reviewed['tables'] if t['file']=='counts.csv.gz')
            require(table['complete'] and table['rows']==400,'Full count inspection failed')
            require(table['integer_columns']==names and table['raw_labeled']==[],'Unexpected count profile')
            selection=dict(file='counts.csv.gz',sheet='table',id='Gene',columns=names,raw_counts_reviewed=True)
            payload=dict(selection=selection,rows=metadata,confirmed=True,overwrite=False,evidence_note='Synthetic independently generated samples, known treatment labels; no real donor assertions.')
            bad=[dict(row) for row in metadata];bad[0]['biological_unit']=''
            await req('POST',base+'/count-review',400,headers=a,json=dict(payload,rows=bad))
            bad=[dict(row) for row in metadata];bad[0]['biological_unit']=bad[1]['biological_unit']
            await req('POST',base+'/count-review',400,headers=a,json=dict(payload,rows=bad))
            await req('POST',base+'/contrast-jobs',400,headers=a,json={'treatment':'treated','control':'control','resource':'standard'})
            saved=await js('POST',base+'/count-review',headers=a,json=payload)
            require(set(saved['conditions'])=={'control','treated'},'Reviewed group mismatch')
            await req('POST',base+'/contrast-jobs',400,headers=a,json={'treatment':'control','control':'control','resource':'standard'})
            j=await js('POST',base+'/contrast-jobs',202,headers=a,json={'treatment':'treated','control':'control','resource':'standard'})
            require(j['objective']=='DESeq2 verified two-group: treated vs control','Trusted contrast route failed')
        jid=j['id']
        (folder/'job_id.txt').write_text(jid,encoding='ascii')
        await req('GET','/jobs/'+jid,404,headers=b)
        if case=='api':
            cancelled=await js('POST','/jobs/'+jid+'/cancel',headers=a,json={})
            require(cancelled['status']=='cancelled','Queued cancellation failed')
            await req('POST','/logout',headers=a,json={})
            await req('GET','/projects',401,headers=a)
            return {'check':'Authentication, origin rejection, owner isolation, local upload, duplicate upload, full count profiling, invalid/duplicate units, missing review, exact contrast, cancellation and logout'}
        queue.start()
        try:
            deadline=time.monotonic()+timeout
            last=''
            while True:
                current=await js('GET','/jobs/'+jid,headers=a)
                label=current['status']+' '+current.get('execution',{}).get('stage','')
                if label!=last:
                    print(case+': '+label,flush=True);last=label
                if current['status'] in TERMINAL:
                    break
                if time.monotonic()>=deadline:
                    await req('POST','/jobs/'+jid+'/cancel',headers=a,json={})
                    raise TimeoutError('QA job exceeded polling limit; cancellation requested')
                await asyncio.sleep(1)
            require(current['status']=='executed_unvalidated',f"Job {current['status']}: {current.get('error')}")
            state=current['execution']
            require(state['completed']==state['total'],'Incomplete execution')
            require(all(any(s['stage']==stage and s['status']=='passed_execution' for s in state['steps']) for stage in ('explore','preprocess','analysis','report')),'Missing passed stage')
            async def artifact(stage,name):
                return (await req('GET',f'/jobs/{jid}/file/{stage}/{name}',headers=a)).content
            details={'job_status':current['status'],'stages':state['completed'],'attempts':len(state['steps'])}
            if case=='bulk':
                raw=await artifact('analysis','deseq2_results.tsv')
                rows=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig')),delimiter='\t'))
                results={r['gene_id']:r for r in rows}
                require(len(rows)==len(results)==400,'Wrong or duplicate result gene count')
                positives=sum(float(results[f'gene_{i:04d}']['log2FoldChange'])>0 for i in range(30))
                negatives=sum(float(results[f'gene_{i:04d}']['log2FoldChange'])<0 for i in range(30,60))
                require(positives>=27 and negatives>=27,'Known synthetic effect direction check failed')
                require(state.get('numerical_validation')=='passed','Arithmetic audit did not pass')
                require((await artifact('report','volcano.png')).startswith(b'\x89PNG\r\n\x1a\n'),'Invalid volcano PNG')
                await artifact('analysis','methods.txt')
                details.update(genes=len(rows),positive_effects_correct=positives,negative_effects_correct=negatives,numerical_audit='passed')
                (folder/'deseq2_results.tsv').write_bytes(raw)
            else:
                result=json.loads(await artifact('analysis','sum.json'))
                require(type(result.get('sum')) in (int,float) and math.isclose(result['sum'],sum(values)),'Computed sum differs from reference')
                require(str(sum(values)) in (await artifact('report','report.txt')).decode(),'Report omitted computed sum')
                require(any(s.get('generator') in ('llm','llm_retry_same_script') and s['status']=='passed_execution' for s in state['steps']),'No successful actual LLM stage')
                details.update(reference_sum=sum(values),actual_sum=result['sum'])
            # Verify a real export, not just the presence of result names.
            bundle=await req('POST','/jobs/'+jid+'/bundle',headers=a,json={'confirmed':True,'include_inputs':False,'include_logs':False})
            with zipfile.ZipFile(io.BytesIO(bundle.content)) as z:
                require(bool(z.namelist()) and z.testzip() is None,'Invalid results archive')
            details['export_zip']='valid'
            return details
        finally:
            queue.shutdown()

if __name__=='__main__':
    case,root,timeout=sys.argv[1:]
    root=Path(root).resolve();root.mkdir(parents=True,exist_ok=True)
    result=asyncio.run(exercise(case,root,int(timeout)))
    (root/'result.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result),flush=True)
