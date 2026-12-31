"""Destructive tests on temporary source copies only. A compilation failure is not a rejection."""
from pathlib import Path
import tempfile,subprocess,shutil,hashlib
src=Path(__file__).resolve().parent
experiments=[
('control','main.cpp','C w=rat(f,100)','C w=rat(f,100)',10,''),
('reverse phase','main.cpp','(1+I()*x)/(1-I()*x)','(1-I()*x)/(1+I()*x)',2,'phase/T'),
('reverse interference','main.cpp','law-Vc+I()*Uc','law-Vc-I()*Uc',10,'Stokes'),
('omit factor two','main.cpp','t+2*r*x*x','t+r*x*x',2,'Stokes'),
('erase nonlinear Damour term','main.cpp','second(c,x)*2*H*db','second(c,x)*0*H*db',10,'horizon'),
('reverse twist current','direct.hpp','return -(t*jt+djd','return (t*jt+djd',10,'direct versus law'),
('wrong angular projector','angular.hpp','rat(-3,350)','rat(-3,351)',3,'horizon'),
('ignore antipode','main.cpp','int sign=c%2?-1:1','int sign=1',26,'direct versus law')]
with tempfile.TemporaryDirectory(dir=src.parent) as tmp:
    for label,file,old,new,idx,cause in experiments:
        for name in ['main.cpp','direct.hpp','angular.hpp','ball.hpp','radial.hpp','build.sh']:
            shutil.copyfile(src/name,Path(tmp)/name)
        p=Path(tmp)/file
        t=p.read_text()
        assert t.count(old)==1,(label,old)
        p.write_text(t.replace(old,new))
        subprocess.run(['bash','build.sh'],cwd=tmp,check=True)
        r=subprocess.run(['./release','256',str(idx)],cwd=tmp,text=True,capture_output=True)
        print(label,'case',idx,hashlib.sha256(p.read_bytes()).hexdigest(),'exit',r.returncode,r.stderr.strip() or r.stdout.splitlines()[-1],flush=True)
        assert (r.returncode==1 and 'FAIL '+cause in r.stderr) if cause else (r.returncode==0 and 'PASS' in r.stdout)
