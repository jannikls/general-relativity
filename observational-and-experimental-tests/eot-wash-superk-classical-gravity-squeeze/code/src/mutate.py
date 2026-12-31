"""Run four malformed-data challenges against the production binary in isolated scratch."""
from pathlib import Path
import tempfile,subprocess,shutil,os,hashlib
Path('.work').mkdir(exist_ok=True)
with tempfile.TemporaryDirectory(dir='.work') as d:
    env=dict(os.environ,TMPDIR=str(Path(d).resolve()),CLANG_MODULE_CACHE_PATH=str(Path(d,'cache').resolve()))
    exe=Path(d,'test')
    subprocess.run(['clang++','-std=c++17','-O2',*os.environ.get('FLINT_FLAGS','').split(),'src/check.cpp','-lflint','-o',exe],env=env,check=True)
    for path in ['data/angles.csv','data/efficiency.csv','data/torque.csv','results/stations.in']:shutil.copy(path,d)
    for name,x,y,diagnostic in [('angles.csv','44,211,1','44,210,1','bin'),('efficiency.csv','349,1713','349,1513','bracket 1.1193'),('torque.csv','0.808,','0.908,','bracket -1e-8'),('stations.in','1.153589456','1.353589456','bracket -1e-8')]:
        p=Path(d,name);old=p.read_text()
        assert x in old
        p.write_text(old.replace(x,y,1))
        r=subprocess.run(['./test','256'],env=env,cwd=d,capture_output=True,text=True)
        print(name,x,'->',y,'exit',r.returncode,r.stderr.strip())
        assert r.returncode==1 and ('FAIL '+diagnostic) in r.stderr
        p.write_text(old)
