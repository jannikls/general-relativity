"""Reintegrate both recorded raw runs from the archive root with Python 3.12."""
import hashlib
from pathlib import Path
import tempfile, subprocess, sys
if not __debug__: raise SystemExit("Use assertions")
log=Path("evidence/scan.log").read_text()
raw=log.split('RAW rows\n')[1].splitlines()
assert len(raw)==5280 and all(len(r.split(","))==12 for r in raw)
digest=hashlib.sha256(('\n'.join(sorted(raw))+'\n').encode()).hexdigest()
assert digest==log.split('RAW signature\n')[1].split()[0]
def verify(data,jobs,n):
    result=subprocess.check_output([sys.executable,'-B','../checks/stats.py',data,jobs],cwd='B',text=True)
    lines=result.splitlines()
    assert len(lines)==18 and lines[0].startswith(f'jobs {n} ') and lines[-1]=='points 113'
    expected=log.split(f'jobs {n} ')[1].split('points 113')[0].splitlines()[1:]
    for row,ref in zip(lines[1:-1],expected,strict=True):
        if row.startswith('last all positive'):
            a,x=row.rsplit(' ',1)
            b,y=ref.rsplit(' ',1)
            assert a==b and abs(float(x)-float(y))<1e-10
        else:assert row==ref,(row,ref)
    print(lines[0],lines[-1],'PASS')
verify('data/scan.csv','data/scan.in',10560)
with tempfile.TemporaryDirectory() as d:
    p=Path(d).resolve()
    (p/'rows').write_text('\n'.join(raw)+'\n')
    (p/'jobs').write_text(''.join(' '.join(t.split(',')[:9])+'\n' for t in raw))
    verify(p/'rows',p/'jobs',5280)

