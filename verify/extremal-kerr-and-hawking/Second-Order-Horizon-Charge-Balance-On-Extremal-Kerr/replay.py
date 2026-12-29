"""Recompute the proof or evolution on personal Modal. Read-only on the host."""
if not __debug__: raise SystemExit("Use unoptimized Python")
import os, re, sys, subprocess, hashlib, io, csv
from pathlib import Path
sys.dont_write_bytecode=True
os.chdir(Path(__file__).resolve().parent)
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
if os.getenv('MODAL_PROFILE')!='personal' or any(os.getenv('MODAL_'+k) for k in ('TOKEN_ID','TOKEN_SECRET','CONFIG_PATH')):
    raise SystemExit('Requires MODAL_PROFILE=personal without credential overrides')
choices=['release','sanitize','mutations','independent','grid0','grid1','grid2']
jobs=sys.argv[1:] or choices
if not set(jobs)<=set(choices): raise SystemExit('Jobs: '+' '.join(choices))
info=subprocess.check_output(['modal','token','info'],text=True)
if not re.search(r'(?m)^\s*Workspace:\s+jannik-21093(?:\s|$)',info):
    raise SystemExit('Unexpected workspace')
import modal
from modal.config import _profile
if _profile!='personal': raise SystemExit('Unexpected SDK profile')
print('personal jannik-21093',modal.__version__)
app=modal.App('kerr-horizon-balance')
image=(modal.Image.from_registry('ubuntu:24.04',add_python='3.12')
       .apt_install('build-essential','g++','clang','libflint-dev','libgmp-dev','libmpfr-dev')
       .pip_install('python-flint==0.9.0','sympy','numpy','scipy'))
@app.function(image=image,cpu=3,memory=12288,max_containers=5,timeout=1500,serialized=True,include_source=False,
              env={'MODAL_PROFILE':'personal','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','OMP_NUM_THREADS':'1',
                   'PYTHONDONTWRITEBYTECODE':'1','UBSAN_OPTIONS':'halt_on_error=1','ASAN_OPTIONS':'halt_on_error=1'})
def execute(job,files,out):
    import os,subprocess,tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as td:
        for name,value in files.items():
            dest=Path(td)/name
            dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(value)
        proc=subprocess.run(['python3','-Bu','remote_job.py',job],capture_output=True,cwd=td)
        if proc.returncode or proc.stderr:
            raise RuntimeError((proc.stdout+proc.stderr).decode()[-2000:])
        return proc.stdout.decode(),{name:(Path(td)/name).read_bytes() for name in out}
def spec(job):
    files=['remote_job.py']
    out=[]
    if job.startswith('grid'):
        files+=['connection.py','evolution.py']
        out=[job+'.csv']
    elif job=='independent':
        files+=['independent.py','cert.txt','witness.txt']
    else:
        files+=['aretakis_r2_cert.cpp','aretakis_r2_raw.py','include/grproof/arb_core.hpp','diagnostics.py']
        if job=='mutations': files.append('witness.txt')
        else: out=['witness.txt','cert.txt','symbolic.log','connection.py','catalog.csv']
    return job,{f:Path(f).read_bytes() for f in files},out
def sha(data):
    return hashlib.sha256(data).hexdigest()
def compare(job,data):
    import diagnostics as d
    i=int(job[-1])
    rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(io.StringIO(data.decode()))]
    a=d.diagnostics(d.trace('modal',i))
    b=d.diagnostics(rows)
    diff=abs(a['comp']-b['comp'])/abs(a['comp'])
    print('compensated',b['comp'],'relative change',diff,'balance',b['balance'])
    d.check(len(rows)==len(d.trace('modal',i)) and rows[-1]['v']==10 and rows[0]['F2']==0,'grid')
    d.check(diff<0.000239 and abs(a['H']-b['H'])<1e-4*abs(a['H']) and b['balance']<1e-8,'grid comparison')
args=[spec(job) for job in jobs]
with app.run():
    print('app',app.app_id,flush=True)
    for (job,inputs,outputs),(log,results) in zip(args,execute.starmap(args),strict=True):
        print('BEGIN',job)
        for name,data in sorted(inputs.items()): print('input',sha(data),name)
        print(log.strip())
        if set(outputs)!=set(results): raise RuntimeError('missing results')
        for name,data in results.items():
            print('output',sha(data),name)
            if job.startswith('grid'): compare(job,data)
            elif data!=Path(name).read_bytes(): raise ArithmeticError(name)
        print('PASS',job,flush=True)
