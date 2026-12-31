"""Initial-wave time refinement at the primary spatial cutoff, before late dephasing."""
from pathlib import Path
import tempfile,subprocess
root=Path(__file__).resolve().parent
def sources():
    files={p:(root/p).read_bytes() for p in ['run.py','setup_star.py','star.py','evolve.cpp']}
    files['run.py']=files['run.py'].replace(b'[16,24,32]',b'[32]').replace(b'[2,1,.5]',b'[1/256,1/512,1/1024]').replace(b'3200',b'8').replace(b'==402',b'==10')
    files['evolve.cpp']=files['evolve.cpp'].replace(b'lround(8/dt)',b'lround(1/dt)')
    return files
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        for k,b in sources().items():(Path(work)/k).write_bytes(b)
        subprocess.run(['python3','run.py','release'],cwd=work,check=True)
        out=root/'data/initial'
        out.mkdir(exist_ok=True)
        for f in (Path(work)/'data/release').glob('*'):(out/f.name).write_bytes(f.read_bytes())
