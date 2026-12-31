"""Deterministic rebuild in a temporary working directory."""
from pathlib import Path
import tempfile,sys,shutil,subprocess
with tempfile.TemporaryDirectory(dir='.',prefix='.replay-') as name:
    root=Path(name)
    shutil.copytree('code',root/'code')
    (root/'lean').mkdir()
    for module in ('Finite','Valuation','Rigidity'):
        shutil.copy('lean/'+module+'.lean',root/'lean')
    def run(*cmd,**kw):subprocess.run(cmd,cwd=root,check=True,**kw)
    run('bash','code/exact.sh')
    for f in [*(root/'logs').glob('*'),root/'lean/Contact.lean',root/'lean/Joint.lean']:
        path=f.relative_to(root)
        if path.name=='environment.txt':continue
        assert path.read_bytes()==f.read_bytes(),path
        print('identical',path,flush=True)
    assert len(list((root/'logs').glob('*')))==12
print('PASS')
