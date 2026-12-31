"""Replay in a fresh directory, then compare every row with the saved tables."""
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

root=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")

def compare(reference, new):
    with reference.open(newline="") as a, new.open(newline="") as b:
        records=list(csv.reader(a))
        replay=list(csv.reader(b))
    assert records[0]==replay[0] and len(records)==len(replay)>1
    count=0
    worst=0.
    for i,(r,s) in enumerate(zip(records[1:],replay[1:]),1):
        assert len(r)==len(s)==len(records[0])
        for k,x,y in zip(records[0],r,s):
            try:
                x,y=float(x),float(y)
            except ValueError:
                assert x==y
                continue
            assert math.isfinite(x) and math.isfinite(y)
            diff=abs(x-y)
            # Platform tolerance, not a discretization estimate.
            tol=2e-10+2e-9*abs(x)
            if k in {"t","n","x","mu","branch","N","steps","fine","first_time","last_time"}:
                tol=0.
            if k in {"K_avg","K_sc","theta2_avg","theta2_sc","th_avg","th_sc"}:
                tol=2e-15+2e-9*abs(x)
            assert diff<=tol,(reference.name,i,k,x,y,tol)
            worst=max(worst,diff)
            count+=1
    print(reference.relative_to(root),len(records)-1,count,"max absolute difference",worst,flush=True)
    return len(records)-1,count

def main():
    with tempfile.TemporaryDirectory() as temp:
        w=Path(temp)
        (w/'replay').mkdir()
        for f in [*root.glob('*.py'),*(root/'replay').glob('*.py')]:
            shutil.copyfile(f,w/f.relative_to(root))
        env=os.environ.copy()
        for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS',
                    'NUMBA_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):
            env[key]='1'
        env['NUMBA_THREADING_LAYER']='workqueue'
        env['TMPDIR']=temp
        def run(script,log,d=w):
            print("running",script,flush=True)
            with (d/log).open('w') as stream:
                subprocess.run([sys.executable,'-B','-W','error',script+'.py'],
                               cwd=d,env=env,stdout=stream,check=True)
            msg=(d/log).read_text().strip().splitlines()[-1]
            assert msg in ('PASS','All checks passed')
            print(script,msg,flush=True)
        run('verify_all','verification.log',w/'replay')
        run('verify_4d_ekg','symbolic.log')
        run('gowdy_check','gowdy.log')
        run('independent_pde','independent.log')
        run('refine','refine.log')
        run('predict','predict.log')
        run('rates_check','rates_check.log')
        tables=sorted([*w.glob('*.csv'),*(w/'replay').glob('*.csv')])
        assert len(tables)==16
        totals=[compare(root/f.relative_to(w),f) for f in tables]
        print("tables, rows, numeric cells",len(totals),*map(sum,zip(*totals)))
        with (w/'fine.csv').open() as f:
            q=list(csv.DictReader(f))[-1]
        assert abs(float(q['B'])-.9877520287)<5e-11
        assert abs(float(q['Kratio'])-3.39658981)<5e-9
        with (w/'independent.csv').open() as f:
            massless=next(r for r in csv.DictReader(f) if r['n']=='3'
                          and r['mu']=='0' and float(r['t'])==96)
        assert abs(float(massless['B'])-1.52705759)<5e-9
        with (w/'slice.csv').open() as f:
            z=list(csv.DictReader(f))
        assert float(z[96]['x'])==1.5
        share=.3*float(z[96]['K2'])/float(q['K_avg'])
        assert .9325<share<.9335
        print("probe",q['B'],q['Kratio'],massless['B'],"branch share",share)
        for key in ('B','Kratio'):
            a=[float(r[key]) for r in z]
            assert min(a)<1<max(a)
            print(key,min(a),max(a),"below unity",sum(v<1 for v in a))
        print("PASS")
if __name__=="__main__":
    main()
