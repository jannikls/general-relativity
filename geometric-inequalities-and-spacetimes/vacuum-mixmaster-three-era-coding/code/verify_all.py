"""Check the supplied data and proof transcripts without compiling or networking."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import re

base=Path(__file__).resolve().parent
os.chdir(base)
if sys.flags.optimize or os.environ.get('PYTHONOPTIMIZE'):
    raise SystemExit('Python assertions must be enabled')
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
         VECLIB_MAXIMUM_THREADS='1',SYMPY_GROUND_TYPES='python',PYTHONDONTWRITEBYTECODE='1')

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def verify_files():
    files=[]
    for p in Path('.').rglob('*'):
        if p.is_symlink(): raise ValueError(p)
        if p.is_file() and p!=Path('SHA256SUMS'):
            files.append(str(p))
    assert ''.join(sha(f)+'  '+f+'\n' for f in sorted(files))==Path('SHA256SUMS').read_text()
    for note in Path('notes').glob('*.md'):
        text=re.sub(r'\\\[.*?\\\]','',note.read_text(),flags=re.S)
        for link in re.findall(r'\]\(([^)]+)\)',text):
            if '://' not in link and not link.startswith('#'):
                assert (note.parent/link.split('#')[0]).is_file(),link
    print('PASS package inventory and hashes',len(files),flush=True)

def kernel_record():
    log=Path('lean/kernel.log').read_text().splitlines()
    report=Path('lean/remote.log').read_text()
    assert len(log)==6 and report.startswith(log[0]+'\nmathlib='+log[1]+'\n')
    assert log[2]==sha('lean/Mixmaster.lean')+'  Mixmaster.lean'
    assert re.fullmatch(r'[a-f0-9]{64}  Mixmaster\.olean',log[3])
    assert log[4:]==['replaying Mixmaster','KERNEL_REPLAY_OK']
    assert report.count('\nREJECTED ')==22 and 'TYPECHECKED 22 mutation controls' in report
    print('PASS recorded kernel replay and mutation count')

if __name__=='__main__':
    verify_files()
    for script in ('cert/verify.py','cert/crosscheck.py','symmetry.py','identities.py',
                   'curvature.py','algebra.py','lean/check.py'):
        subprocess.run([sys.executable,'-B',script],env=env,check=True)
    kernel_record()
    verify_files()
    print('PASS finite checks. The analytic estimates require the accompanying proofs.')
