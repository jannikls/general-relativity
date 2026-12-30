"""Verify the archive offline. No C++ compiler, Lean, network or LaTeX required."""
import hashlib, json, os, re, subprocess, sys, tempfile
from pathlib import Path
from collections import Counter
if not __debug__ or 'PYTHONOPTIMIZE' in os.environ:
    raise SystemExit('Use Python with assertions enabled and PYTHONOPTIMIZE unset.')
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parent
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
         VECLIB_MAXIMUM_THREADS='1',SYMPY_GROUND_TYPES='python')
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def inventory():
    files=sorted(p for p in D.rglob('*') if p.is_file() and p!=D/'SHA256SUMS')
    assert all(not p.is_symlink() for p in D.rglob('*'))
    assert (D/'SHA256SUMS').read_text()==''.join(sha(p)+'  '+p.relative_to(D).as_posix()+'\n' for p in files),'archive inventory'
    print(len(files),'payload hashes and exact inventory passed')
def records():
    d=D/'formal'
    log=(d/'proofs.log').read_text()
    for name in ['Tower.lean','NHKN.lean','mutations.py','controls.py','second.py','lean_check.py']:
        assert log.splitlines().count(sha(d/name)+'  '+name)==1
    assert (d/'lean-toolchain').read_text().strip()=='leanprover/lean4:v4.37.1'
    assert log.count('Lean (version 4.37.1, x86_64-unknown-linux-gnu, commit 6be762c4573d467cf3159beda61a8e74cc269a36, Release)')==1
    for p in (D/'law/lean').iterdir():assert p.read_bytes()==(d/p.name).read_bytes()
    declarations={}
    for module,count in [('Tower',14),('NHKN',28)]:
        src=(d/(module+'.lean')).read_text()
        names=re.findall(r'^(?:theorem|lemma) (\w+)',src,re.M)
        assert len(set(names))==len(names)==count
        assert not re.search(r'\b(sorry|admit|axiom|unsafe)\b',src)
        for n in names:
            assert log.splitlines().count("'"+module+'.'+n+"' depends on axioms: [propext, Classical.choice, Quot.sound]")==1,n
        declarations[module]=names
    assert log.count('depends on axioms')==42
    for token in ['BASELINES 14','REJECTED 14/14','Signatures 14/14','Baseline 14/14','ALL 14 REJECTED','CONTROLS 28','REJECTED 28/28']:
        assert log.splitlines().count(token)==1
    assert log.endswith('PASS both modules\n')
    a,b=log.split('ALL 14 REJECTED')
    for s,k,m in [(a,'REJECT','Tower'),(a,'REFUSE','Tower'),(b,'REJECT','NHKN')]:
        assert Counter(re.findall('^'+k+r' (\w+) .+',s,re.M))==Counter(declarations[m]),(m,k)
    print('Lean 4.37.1 records passed for 42 declarations and 56 rejected changes')
def run(name,cwd=None,quiet=False):
    p=D/name
    print('Checking',name,flush=True)
    subprocess.run([sys.executable,'-B',str(p)],cwd=cwd or p.parent,env=env,check=True,
                   stdout=subprocess.DEVNULL if quiet else None)
def main():
    inventory()
    records()
    versions=json.loads((D/'versions.json').read_text())
    assert sha(D/'band/other/independent.cpp')==versions['coframe'][1]
    assert sha(D/'independent/src/guess.txt')==sha(D/'law/charged/guess.txt')
    with tempfile.TemporaryDirectory() as work:
        d=Path(work)
        (d/'src').mkdir()
        run('band/checks/ghost.py',d,True)
        assert sha(d/'src/ghost.inc')==sha(D/'band/src/ghost.inc')
    for job in ['band/verify_all','band/checks/breaker','band/negative','band/other/verify',
                'law/verify_all','independent/verify','independent/extras']:
        run(job+'.py')
    inventory()
    print('PASS offline verification')
if __name__=='__main__':main()
