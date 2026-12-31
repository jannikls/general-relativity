"""Halve a family in all copies, requiring rejection at the independent conversion step."""
from decimal import Decimal
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Enable assertions for the test suite")

def scale(m):
    return m[1]+str(Decimal(m[2])/2)

def run(work, *flags):
    return subprocess.run([sys.executable,*flags,'src/verify.py'],
                          cwd=work, text=True, capture_output=True)

tests = [
    ('helical',r'((?:Y_bound|eta_bound) \[)([-+.0-9e]+)'),
    ('modes',r'((?:Y_per_dlnk_bound|eta_per_dlnk_bound) \[)([-+.0-9e]+)'),
    ('bounds',r'(^improved_rough_Y \[)([-+.0-9e]+)')]

with tempfile.TemporaryDirectory() as work:
    for folder in ['src','logs','lean','results']:
        shutil.copytree(folder,Path(work)/folder)
    clean=run(work)
    assert clean.returncode==0,clean.stderr
    print(clean.stdout,end='')
    disabled=run(work,'-O')
    assert disabled.returncode!=0 and 'PYTHONOPTIMIZE' in disabled.stderr
    for name,pattern in tests:
        docs={f:f.read_text() for f in (Path(work)/'results').glob('*/'+name+'-*.txt')}
        assert len(docs)==6
        for f,body in docs.items():
            new,n=re.subn(pattern,scale,body,flags=re.M)
            assert n==(1 if name=='bounds' else 4)
            f.write_text(new)
        r=run(work)
        print('halved '+name+' output across six runs, validator exit',r.returncode, r.stderr.splitlines()[-1:] or 'ACCEPT')
        assert r.returncode!=0 and 'conversion mismatch' in r.stderr
        for f,body in docs.items():
            f.write_text(body)
    assert run(work).returncode==0
