import sys
if not __debug__ or sys.flags.optimize:
    raise SystemExit('Refusing optimized Python. Assertions required.')
sys.dont_write_bytecode=True
from pathlib import Path
import subprocess,concurrent.futures,os
root=Path(__file__).resolve().parent
os.chdir(root)

def run(case):
    args=['prove.py',case] if case in ('radiation','node','visibility','stars') else [case+'.py']
    return subprocess.run([sys.executable,'-B','-u']+args,cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)

if __name__=='__main__':
    cases=['radiation','visibility','node','stars','derive','identities','diagnostics']
    with open('replay.log','w') as stream,concurrent.futures.ThreadPoolExecutor(4) as pool:
        jobs={pool.submit(run,case):case for case in cases}
        failed=[]
        for job in concurrent.futures.as_completed(jobs):
            case=jobs[job]
            r=job.result()
            print('===',case,'exit',r.returncode,'===',file=stream)
            print(r.stdout,file=stream,flush=True)
            print(case,r.returncode,flush=True)
            if r.returncode:failed.append(case)
        if failed:raise SystemExit('Failures '+str(failed))
        print('All implemented checks passed. See the accompanying monograph for scope.',file=stream)
    Path('replay.log').replace('results.log')
