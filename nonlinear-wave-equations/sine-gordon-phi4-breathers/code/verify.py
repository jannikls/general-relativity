"""Offline replay of the archived evidence. Run with unoptimized Python 3."""
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Run Python without -O')
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',GRPROOF_LOCAL_MAX_THREADS='2',
                  MODAL_PROFILE='personal',PYTHONDONTWRITEBYTECODE='1')

def inventory():
    registered=set()
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        digest, name=line.split('  ',1)
        path=ROOT/name
        assert name not in registered and not Path(name).is_absolute() and '..' not in Path(name).parts
        assert path.is_file() and not path.is_symlink() and path.resolve().is_relative_to(ROOT),name
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,name
        registered.add(name)
    assert {'verify.py','verification.log','lean/replay.log','README.md'}<=registered
    for name in sorted(registered):
        if name.endswith('.md'):
            for target in re.findall(r'\]\(([^)]+)\)',(ROOT/name).read_text()):
                if target.startswith(('https://','http://','#')):continue
                dest=((ROOT/name).parent/target.split('#')[0]).resolve()
                assert dest.exists() and dest.is_relative_to(ROOT),(name,target)
    print('PASS',len(registered),'companion file hashes and local documentation links',flush=True)

def calculations():
    for name in ('check/fields.py','check/intervals.py','check/streams.py','check/records.py',
                 'check/stokes.py','lean/replay.py'):
        print('Running',name,flush=True)
        path=ROOT/name
        subprocess.run([sys.executable,'-B',path.name],cwd=path.parent,check=True)
    print('PASS recorded evidence. Fresh integrations and live Lean replay are separate commands.',flush=True)

if __name__=='__main__':
    inventory()
    calculations()
    inventory()
