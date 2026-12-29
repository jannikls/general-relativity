if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
from pathlib import Path
import hashlib
root=Path(__file__).resolve().parent
target=lib=root
def sha(blob):return hashlib.sha256(blob).hexdigest()
def contents():
    def read(f):return (target/f).read_bytes()
    base=read('massive_scc_r2_cert.cpp')
    assert base.count(b'family?A(0):')==2
    src={k:read(k+'.cpp') for k in ('angular','barrier','monopole')}
    src.update(curves=base, rotated=base.replace(b'family?A(0):',b'family?(A(3)/8):'),
        points=b'#define main cloud_only_main\n'+base+read('point.inc'),
        precision=b'#define main cloud_only_main\n'+base.replace(b'1e-13',b'1e-65').replace(b'n<=220',b'n<=600')+read('precision.inc'),
        evolution=read('interior.cpp'),refined=read('interior.cpp').replace(b'level>2',b'level>4'))
    headers={k:(lib/k).read_bytes() for k in ['include/grproof/arb_core.hpp','include/grproof/ode_taylor.hpp']}
    jobs={k:['point'] if k=='points' else list(map(str,range(7))) if k=='precision' else read(k+'.jobs').decode().splitlines() for k in src}
    archives={k:target/(k+('.csv' if k in ['evolution','refined'] else '.txt')) for k in src}
    return src,headers,jobs,archives
common=['-std=c++20','-ffp-contract=off','-pthread','-Iinclude']
options={'release':['-O2'],'sanitize':['-O1','-fsanitize=address,undefined','-ftrapv','-fno-sanitize-recover=all','-fno-omit-frame-pointer','-no-pie']}
