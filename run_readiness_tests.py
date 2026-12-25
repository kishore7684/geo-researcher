"""GEO Researcher QA: run from repository root. Python standard library launcher.

Reports distinguish tested, failed, unavailable and deliberately untested cases.
No real user data is accessed. Live jobs use the existing offline container
sandbox and synthetic data. No dependency downloads or production DB writes.
"""
import argparse
import datetime as dt
import html
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from urllib.request import urlopen
from uuid import uuid4

ROOT=Path(__file__).resolve().parent
UNTESTED=[
    'Real public-data biological replication and independently refitted statistical benchmarks',
    'Full live single-cell, methylation, multiome, trajectory, GRN and enrichment workflows',
    'Browser UI click-through and visual accessibility; real TCP serving / reverse proxy',
    'Concurrent load, sustained uptime, database backups and disaster recovery',
    'Third-party security review, dependency vulnerability scanning, deployment hardening and billing',
]

class Runner:
    def __init__(self,folder):
        self.folder=folder;self.results=[]
    def record(self,name,status,detail='',seconds=0,log=None,metrics=None):
        row=dict(name=name,status=status,detail=detail,seconds=round(seconds,2))
        if log:row['log']=str(log.relative_to(self.folder)).replace(os.sep,'/')
        if metrics is not None:row['metrics']=metrics
        self.results.append(row);print(f'[{status}] {name}: {detail}',flush=True)
        self.report()
        return row
    def command(self,name,args,logname,timeout,success=None):
        path=self.folder/logname;t=time.monotonic()
        try:
            print(f'[RUN] {name} (log: {path})',flush=True)
            with path.open('wb') as f:
                proc=subprocess.Popen(args,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
                try:
                    while True:
                        remaining=timeout-(time.monotonic()-t)
                        if remaining<=0:raise subprocess.TimeoutExpired(args,timeout)
                        try:rc=proc.wait(timeout=min(15,remaining));break
                        except subprocess.TimeoutExpired:
                            print(f'[RUN] {name}: {int(time.monotonic()-t)}s elapsed',flush=True)
                except (KeyboardInterrupt,subprocess.TimeoutExpired):
                    proc.kill();proc.wait()
                    raise
            tail=read_tail(path)
            if rc:
                return self.record(name,'FAIL',f'Exit {rc}; see log',time.monotonic()-t,path)
            status,detail,metrics=success(tail) if success else ('PASS','Completed',None)
            return self.record(name,status,detail,time.monotonic()-t,path,metrics)
        except subprocess.TimeoutExpired:
            return self.record(name,'FAIL',f'Time limit exceeded ({timeout}s)',time.monotonic()-t,path)
        except OSError as e:
            return self.record(name,'BLOCKED',str(e)[:400],time.monotonic()-t,path)
        except Exception as e:
            return self.record(name,'FAIL',f'Result validation: {e}',time.monotonic()-t,path)
    def report(self,final=False):
        verdict=verdict_for(self.results) if final else 'RUNNING — provisional report'
        counts={s:sum(r['status']==s for r in self.results) for s in ('PASS','FAIL','BLOCKED','SKIP','PARTIAL')}
        data=dict(created=dt.datetime.now(dt.timezone.utc).isoformat(),verdict=verdict,
                  coverage_note='Local QA only; not a production or clinical deployment certification.',
                  counts=counts,checks=self.results,not_covered=UNTESTED)
        (self.folder/'readiness.json').write_text(json.dumps(data,indent=2,ensure_ascii=False),encoding='utf-8')
        esc=lambda x:html.escape(str(x),quote=True)
        rows=[]
        for r in self.results:
            log=f'<a href="{esc(r["log"])}">Log</a>' if r.get('log') else '—'
            metrics='<details><summary>Metrics</summary><pre>'+esc(json.dumps(r['metrics'],indent=2))+'</pre></details>' if r.get('metrics') else ''
            rows.append(f'<tr><td>{esc(r["name"])}</td><td class="{esc(r["status"])}">{esc(r["status"])}</td><td>{esc(r["seconds"])} s</td><td>{esc(r["detail"])}{metrics}</td><td>{log}</td></tr>')
        doc='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>GEO Researcher readiness</title>
<style>body{font:15px system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;color:#163047;background:#f7f9fb}h1{font-size:26px}table{border-collapse:collapse;width:100%;background:white}th,td{text-align:left;vertical-align:top;padding:12px;border-bottom:1px solid #dbe2e9}th{background:#e6edf4}.PASS{color:#146c43;font-weight:700}.FAIL{color:#b91c1c;font-weight:700}.BLOCKED,.PARTIAL,.SKIP{color:#8a5511;font-weight:700}pre{white-space:pre-wrap;overflow-wrap:anywhere}a{color:#176698}caption{text-align:left;padding:10px;font-weight:600}</style><body>'''
        doc+=f'<h1>GEO Researcher — local readiness</h1><p><strong>{esc(verdict)}</strong></p><p>{esc(data["coverage_note"])}</p><p>{esc(" · ".join(f"{k}: {v}" for k,v in counts.items()))}</p>'
        doc+='<table><caption>Executed checks</caption><thead><tr><th>Check</th><th>Status</th><th>Time</th><th>Detail</th><th>Evidence</th></tr></thead><tbody>'+''.join(rows)+'</tbody></table>'
        doc+='<h2>Not covered by this runner</h2><ul>'+''.join('<li>'+esc(x)+'</li>' for x in UNTESTED)+'</ul><p><a href="readiness.json">Machine-readable JSON report</a></p></body></html>'
        (self.folder/'readiness.html').write_text(doc,encoding='utf-8')

def read_tail(path,limit=100000):
    with path.open('rb') as f:
        f.seek(max(0,path.stat().st_size-limit));return f.read().decode('utf-8','replace')

def verdict_for(results):
    statuses={r['status'] for r in results}
    if 'FAIL' in statuses:return 'NOT READY — failures found'
    if statuses & {'BLOCKED','PARTIAL','SKIP'}:return 'INCOMPLETE — checks blocked or not run'
    return 'SELECTED LOCAL CHECKS PASSED — production readiness not established'

def regression_summary(tail):
    ran=re.search(r'Ran (\d+) tests? in ',tail)
    require_ok=bool(re.search(r'^OK(?: \([^\n]*\))?\s*$',tail,re.M))
    if not ran or not require_ok or int(ran.group(1))==0:raise ValueError('Could not prove a nonempty passing test suite')
    count=int(ran.group(1))
    skip=re.search(r'skipped=(\d+)',tail);skipped=int(skip.group(1)) if skip else 0
    # Expected failures are not counted as passes.
    expected=re.search(r'expected failures=(\d+)',tail);expected=int(expected.group(1)) if expected else 0
    return ('PARTIAL' if skipped or expected else 'PASS',
            f'{count} tests reported; {skipped} skipped; {expected} expected failures',
            dict(tests=count,skipped=skipped,expected_failures=expected))

def docker_check(r):
    t=time.monotonic();log=r.folder/'docker_preflight.log'
    try:
        # Match actual project image. No pull or build.
        from backend.services.dynamic_executor import preflight
        image=preflight()
        log.write_text('Linux daemon and local image verified: '+image,encoding='utf-8')
        return r.record('Docker daemon and existing image','PASS','Linux Docker and configured local image available',time.monotonic()-t,log,{'image_id':image})
    except Exception as e:
        log.write_text(str(e),encoding='utf-8')
        return r.record('Docker daemon and existing image','BLOCKED','Start Docker Desktop and check the configured image; see log',time.monotonic()-t,log)

def ollama_check(r):
    t=time.monotonic();log=r.folder/'ollama_preflight.log'
    try:
        model=os.getenv('LLM_MODEL','phi4-mini:latest')
        with urlopen('http://localhost:11434/api/tags',timeout=8) as f:
            data=json.loads(f.read(1024*1024))
        names=[x['name'] for x in data['models']]
        log.write_text(json.dumps({'configured_model':model,'available_models':names},indent=2),encoding='utf-8')
        if model not in names and model+':latest' not in names:
            return r.record('Ollama model available','BLOCKED','Configured model is not installed; no model will be downloaded',time.monotonic()-t,log)
        return r.record('Ollama model available','PASS','Local server responds and configured model exists',time.monotonic()-t,log,{'model':model})
    except Exception as e:
        log.write_text(str(e),encoding='utf-8')
        return r.record('Ollama model available','BLOCKED','Local Ollama unreachable; see log',time.monotonic()-t,log)

def llm_check(r):
    from backend.services.dynamic_llm import llm_provider, deepseek_preflight, LLMConnectionError
    t=time.monotonic();log=r.folder/'deepseek_preflight.log'
    try:
        if llm_provider()=='ollama':
            return ollama_check(r)
        info=deepseek_preflight()
        log.write_text(json.dumps(info,indent=2),encoding='utf-8')
        return r.record('DeepSeek model available','PASS','API configuration/model verified; no generation or balance check',time.monotonic()-t,log,info)
    except LLMConnectionError as e:
        log.write_text(str(e),encoding='utf-8')
        return r.record('LLM provider available','BLOCKED',str(e),time.monotonic()-t,log)
    except Exception:
        log.write_text('Invalid provider preflight response.',encoding='utf-8')
        return r.record('LLM provider available','BLOCKED','Provider preflight failed; check configuration',time.monotonic()-t,log)

def cleanup_case(folder):
    """On failure/timeout only, remove containers owned by this isolated QA job."""
    marker=folder/'job_id.txt'
    if not marker.exists():return None
    jid=marker.read_text(encoding='ascii').strip()
    if not re.fullmatch('[a-f0-9]{32}',jid):return 'Invalid QA job identifier; inspect manually'
    try:
        # Confirm ID belongs to the isolated database created by our test.
        import sqlite3
        with sqlite3.connect(folder/'isolated_workspace'/'workspace.sqlite3') as db:
            if not db.execute('SELECT 1 FROM jobs WHERE id=?',(jid,)).fetchone():
                return 'QA job ownership not confirmed; inspect manually'
        from backend.services.workspace_queue import cleanup
        cleanup(jid)
    except Exception as e:return 'QA cleanup could not be confirmed: '+str(e)[:300]
    return None

def run_case(r,case,name,timeout,live=False):
    folder=r.folder/case;folder.mkdir()
    def summary(_):
        metrics=json.loads((folder/'result.json').read_text(encoding='utf-8'))
        if not metrics:raise ValueError('Missing case metrics')
        return 'PASS','Synthetic case verified end to end',metrics
    # Reserve time for imports, fixture and cancellation; process timeout is hard.
    try:
        row=r.command(name,[sys.executable,str(ROOT/'qa'/'readiness_cases.py'),case,str(folder),str(timeout)],case+'.log',timeout+60,summary)
    except KeyboardInterrupt:
        if live:
            warning=cleanup_case(folder)
            if warning:r.record(name+' container cleanup','PARTIAL',warning)
        raise
    if live and row['status']!='PASS':
        warning=cleanup_case(folder)
        if warning:r.record(name+' container cleanup','PARTIAL',warning)
    return row

def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--regression-only',action='store_true',help='Run only existing automated regression tests')
    mode.add_argument('--offline',action='store_true',help='Regression + synthetic API (no Docker or LLM calls)')
    mode.add_argument('--live-only',action='store_true',help='Repeat isolated API, Docker and LLM checks without rerunning the regression suite')
    p.add_argument('--skip-dynamic',action='store_true',help='Skip live LLM job but still test Docker bulk if available')
    p.add_argument('--job-timeout',type=int,default=1200,help='Per live job polling limit, seconds (default 1200)')
    args=p.parse_args()
    if not 30<=args.job_timeout<=7200:p.error('--job-timeout must be 30–7200 seconds')
    if not (ROOT/'backend'/'workspace_app.py').is_file() or not (ROOT/'tests').is_dir():
        p.error('Extract this patch into the GEO Researcher repository root')
    folder=ROOT/'qa_reports'/(dt.datetime.now().strftime('%Y%m%d_%H%M%S')+'_'+uuid4().hex[:8])
    folder.mkdir(parents=True)
    print('QA reports:',folder,flush=True)
    r=Runner(folder)
    try:
        if args.live_only:
            r.record('Regression suite','SKIP','Not requested (--live-only)')
        else:
            r.command('Regression suite',[sys.executable,'-m','unittest','discover','-s','tests','-p','test*.py','-v'],'regression.log',900,regression_summary)
        if args.regression_only:
            r.record('Synthetic API and live workflows','SKIP','Not requested (--regression-only)')
        else:
            try:import httpx
            except ImportError:api_ok=False;r.record('Synthetic authenticated API','BLOCKED','Install optional test dependency: python -m pip install httpx')
            else:api_ok=run_case(r,'api','Synthetic authenticated API',120)['status']=='PASS'
            if args.offline:
                r.record('Docker and LLM live execution','SKIP','Not requested (--offline)')
            else:
                docker_ok=docker_check(r)['status']=='PASS'
                llm_ok=llm_check(r)['status']=='PASS'
                if docker_ok and api_ok:run_case(r,'bulk','Live Docker reviewed DESeq2',args.job_timeout,live=True)
                else:r.record('Live Docker reviewed DESeq2','BLOCKED','Needs passing API and Docker preflight')
                if args.skip_dynamic:r.record('Live LLM-generated pipeline','SKIP','Not requested (--skip-dynamic)')
                elif docker_ok and llm_ok and api_ok:run_case(r,'dynamic','Live LLM-generated pipeline',args.job_timeout,live=True)
                else:r.record('Live LLM-generated pipeline','BLOCKED','Needs passing API, Docker and LLM preflight')
    except KeyboardInterrupt:
        r.record('Run interrupted','PARTIAL','User cancelled; inspect any live QA jobs and container labels before deleting reports')
    finally:r.report(final=True)
    print('\n'+verdict_for(r.results),flush=True)
    print('HTML:',folder/'readiness.html','\nJSON:',folder/'readiness.json',flush=True)
    statuses={x['status'] for x in r.results}
    if 'FAIL' in statuses:return 1
    if statuses & {'BLOCKED','PARTIAL'}:return 2
    return 0

if __name__=='__main__':
    raise SystemExit(main())
