"""Run one reproduction in a disposable working directory."""
from pathlib import Path
import tempfile,subprocess,sys,shutil,os
root=Path(__file__).resolve().parents[1]
if len(sys.argv)!=2 or sys.argv[1] not in ('arb','stress','lean'):
    raise SystemExit('usage: python3 checks/build.py arb|stress|lean')
job=sys.argv[1]
with tempfile.TemporaryDirectory() as work:
    wd=Path(work)/'src'
    shutil.copytree(root/'src',wd)
    shutil.copy(root/'checks'/(job+'.sh'),wd)
    if job=='stress':
        (wd.parent/'data').mkdir()
        shutil.copy(root/'data/bounds.tsv',wd.parent/'data')
    run=subprocess.run(['bash',job+'.sh'],cwd=wd,env=dict(os.environ,TMPDIR=work))
    run.check_returncode()
    if job=='arb':
        subprocess.run([sys.executable,'-B','src/verify.py',str(wd/'256.tsv'),str(wd/'512.tsv')],cwd=root,check=True)
