"""Remote stage check. Check every manifest path and every replay product."""
import os,sys,ast,hashlib,shutil
from pathlib import Path
src=Path('candidate').resolve()
sys.path.insert(0,str(src/'src'))
import guard
def mutate(f,test):
    if not f.is_file():raise RuntimeError('missing clean input',f)
    b=f.read_bytes()
    try:
        f.write_bytes(b+b' ')
        try:test()
        except ValueError as e:
            if 'Integrity' not in str(e):raise
            print('rejected',f)
        else:raise RuntimeError('false accept',f)
    finally:f.write_bytes(b)
work=Path('sweep'+str(sys.flags.optimize))
shutil.copytree(src,work)
os.chdir(work)
guard.archive()
n=0
for f in Path('src').glob('*.py'):
    tree=ast.parse(f.read_text())
    if any(isinstance(a,ast.Assert) for a in ast.walk(tree)):raise RuntimeError(f)
    n+=sum(isinstance(a,ast.Raise) and isinstance(a.exc,ast.Call) and getattr(a.exc.func,'id','')=='AssertionError' for a in ast.walk(tree))
if n!=69:raise RuntimeError(n)
for line in Path('SHA256SUMS').read_text().splitlines():
    f=Path(line.split(maxsplit=1)[1])
    mutate(f,guard.archive)
guard.archive()
os.chdir('..')
os.chdir('replay')
guard.files(*guard.REPLAY)
for name in guard.REPLAY:
    mutate(Path(name),lambda:guard.files(name))
guard.files(*guard.REPLAY)
print('PASS optimization',sys.flags.optimize,'explicit checks',n,'protected paths',len(Path('../candidate/SHA256SUMS').read_text().splitlines()),'replay files',len(guard.REPLAY))
