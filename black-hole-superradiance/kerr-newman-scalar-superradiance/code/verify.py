if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
import os, hashlib, subprocess, sys, time, argparse, tempfile
from pathlib import Path
root=Path(__file__).resolve().parent
os.chdir(root)
sys.dont_write_bytecode=True
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
programs={
'formulas':['checks/check_metric.py','flux/algebra.py','radial/algebra.py','peak/algebra.py'],
'tables':['checks/seams.py','peak/ledger.py'],
'spin':['checks/native.py spin'],
'global':['checks/native.py global'],
'sectors':['checks/native.py sectors'],
'flux':['checks/native.py flux'],
'first':['checks/trace.py c'],
'refine':['checks/trace.py refine'],
'branch':['checks/trace.py d'],
'disks':['checks/disks256.py'],
'nodes':['checks/nodes256.py'],
'surface':['checks/surface256.py'],
'curvature':['checks/directions256.py']}
def inventory():
    entries=[]
    for f in sorted(root.rglob('*')):
        assert not f.is_symlink()
        if f.is_file() and f!=root/'SHA256SUMS' and '__pycache__' not in f.parts:
            entries.append(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.relative_to(root).as_posix()+'\n')
    assert (root/'SHA256SUMS').read_bytes()==''.join(entries).encode(),'file inventory mismatch'
    print('PASS exact file inventory',len(entries),flush=True)
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--stage',choices=list(programs),action='append')
    options=cli.parse_args()
    inventory()
    jobs=int(os.environ.get('KN_JOBS','1'))
    assert 1<=jobs<=16
    start=time.monotonic()
    with tempfile.TemporaryDirectory() as cache:
        os.environ.update(CLANG_MODULE_CACHE_PATH=cache,XDG_CACHE_HOME=cache)
        for stage in options.stage or programs:
            print('BEGIN',stage,flush=True)
            for cmd in programs[stage]:
                subprocess.run([sys.executable,'-Bu',*cmd.split()],check=True)
            print('PASS stage',stage,round(time.monotonic()-start,2),'s cumulative',flush=True)
    inventory()
    print('PASS',options.stage or 'complete numerical replay')
