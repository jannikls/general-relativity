"""One unchanged worker and three deliberate mathematical changes. Use a disposable build directory."""
from pathlib import Path
import subprocess as sp
import sys
import hashlib
from panels import panel, header, CENTER
changes=[
 ('control','one-z*z','one-z*z'),
 ('interference','B.conj()+z*rho*U','B.conj()-z*rho*U'),
 ('subtraction','square_norm()-H*H*P','square_norm()+H*H*P'),
 ('phase','cis(2*w*travel(1,r))','cis(-2*w*travel(1,r))')]
def variants():
    src=Path('sample.cpp').read_text()
    for name,p,q in changes:
        assert src.count(p)==1
        data=src.replace(p,q)
        yield name,data,hashlib.sha256(data.encode()).hexdigest()
if __name__=='__main__':
    host=sys.argv[1]
    assert host in ['x86a','x86b','arm']
    for name,data,sha in variants():
        Path('variant.cpp').write_text(data)
        sp.run(['sh','build.sh','variant','sample'],check=True)
        if name=='control':
            header(host,'sample','sample',1)
        print('VARIANT',name,sha,flush=True)
        print(panel((1,54)),flush=True)
    print('PASS 4')
