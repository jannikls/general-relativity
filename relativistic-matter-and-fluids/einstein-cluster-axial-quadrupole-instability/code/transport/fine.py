"""Resolve the narrowest two bands with a four-times finer background."""
from pathlib import Path
import tempfile,subprocess
root=Path(__file__).resolve().parent
def sources():
    files={p:(root/p).read_bytes() for p in ['run.py','setup_star.py','star.py','evolve.cpp']}
    files['setup_star.py']=files['setup_star.py'].replace(b'=star(sig,refine)',b'=star(sig,4)')
    files['run.py']=files['run.py'].replace(b'[0,10,1,3,30]',b'[1,3]').replace(b'[16,24,32]',b'[64,96,128]').replace(b'[2,1,.5]',b'[1]')
    return files
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        for k,b in sources().items():(Path(work)/k).write_bytes(b)
        subprocess.run(['python3','run.py','release'],cwd=work,check=True)
        out=root/'data/fine'
        out.mkdir(exist_ok=True)
        for f in (Path(work)/'data/release').glob('*'):(out/f.name).write_bytes(f.read_bytes())
