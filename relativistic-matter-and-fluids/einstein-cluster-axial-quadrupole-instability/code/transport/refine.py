"""Small-step stress test of the warmest case, and the longer-window width 0.01."""
from pathlib import Path
import tempfile,subprocess
root=Path(__file__).resolve().parent
def sources(variant):
    files={p:(root/p).read_bytes() for p in ['run.py','setup_star.py','star.py','evolve.cpp']}
    if variant=='hot':
        files['run.py']=files['run.py'].replace(b'[0,10,1,3,30]',b'[30]').replace(b'[16,24,32]',b'[32]').replace(b'[2,1,.5]',b'[.25,.125,.0625]')
    else:
        files['run.py']=files['run.py'].replace(b'[0,10,1,3,30]',b'[10]').replace(b'[16,24,32]',b'[48,64]').replace(b'14,1,3,[2,1,.5]',b'5,1,5,[1]').replace(b'3200',b'8000').replace(b'==402',b'==1002')
        files['setup_star.py']=files['setup_star.py'].replace(b'1,2700',b'1,5400').replace(b'r<2400',b'r<4800')
    return files
if __name__=='__main__':
    import sys
    variant=sys.argv[1]
    with tempfile.TemporaryDirectory() as work:
        for k,b in sources(variant).items():(Path(work)/k).write_bytes(b)
        subprocess.run(['python3','run.py','release'],cwd=work,check=True)
        out=root/'data'/variant
        out.mkdir(exist_ok=True)
        for f in (Path(work)/'data/release').glob('*'):(out/f.name).write_bytes(f.read_bytes())
