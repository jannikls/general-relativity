"""Generate SU(2) overlaps from source only. Each invocation uses one numerical worker."""
import sys, subprocess as sp, hashlib, io, tarfile, json, os, re, shlex
from pathlib import Path
from base64 import b64decode
from decimal import Decimal
pin='f81981ce12f300b2d2bbd07cade68eb933ec13e2'
def sources():
    data=io.BytesIO()
    with tarfile.open(fileobj=data,mode='w:gz') as t:
        for path,digest in json.loads(Path('canli.json').read_text()).items():
            f=Path('work',Path(path).name)
            raw=f.read_bytes() if f.exists() else sp.check_output(['curl','-fsSL','--retry','3',f'https://raw.githubusercontent.com/arhancanli/yang-mills-mass-gap/{pin}/seeds/{path}'])
            assert hashlib.sha256(raw).hexdigest()==digest
            s=raw.decode()
            if path.endswith('.py'):
                s=s.replace('ctx.prec = 128',"ctx.prec = int(os.getenv('BITS','256'))")
            if path.endswith('boxes3.py'):
                s=s.replace('(a-ea)*(v-e)','max(0,a-ea)*max(0,v-e)').replace('dl*dl-c*c','max(0,dl)**2-c*c').replace('al*ss-c*c','max(0,al)*max(0,ss)-c*c')
            if path.endswith('islice.py'):
                s=s.replace('e0, e1, rr)]','e0, e1, rr, W0*W0, e0/KS)]').replace('np.zeros(7)','np.zeros(9)').replace('4, 5, 6]]','4, 5, 6, 7, 8]]').replace('in v[:6]', 'in v')
                assert 'e0/KS' in s
                s=s.replace('s.ncut2 < .1','s.ncut2 < .8')
                s=s.replace('0, 0), 1, 8, 8)] if bl','0, 0), 1, 10, 8)] if bl')
            if path.endswith('islice.py') or path.endswith('iboxes.py'):
                s=s.replace('for n in range(m+1, 34))','for n in range(m+1, 34))+arb(\'1e-20\')').replace('for k in range(NMx+1, 34))','for k in range(NMx+1, 34))+A(\'1e-20\')')
            b=s.encode()
            h=tarfile.TarInfo(path);h.size=len(b);t.addfile(h,io.BytesIO(b))
    return data.getvalue()
env="""
set -eu
export LAYER_GB=2.8 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD" UV_CACHE_DIR="$PWD/cache" PYTHONDONTWRITEBYTECODE=1 PIP_DISABLE_PIP_VERSION_CHECK=1
if [ "$(uname)" = Darwin ]; then
 uv venv --python 3.12 env
 uv pip install --python env/bin/python numpy==2.6.0 scipy==1.18.1 python-flint==0.9.0
else
 ulimit -v 5100000
 python3 -m venv env
 env/bin/python -m pip install -q --no-cache-dir --only-binary=:all: numpy==2.6.0 scipy==1.18.1 python-flint==0.9.0
fi
p="$PWD/env/bin/python"
$p -c 'import numpy,scipy,flint;print(numpy.__version__,scipy.__version__,flint.__version__)'
$p shells.py 2 12 shells2.json >/dev/null
cd v3/interval
clang -O3 -ffp-contract=off -fno-fast-math -ftrapv ilayer.c -lm -o layer
clang -O3 -ffp-contract=off -fno-fast-math -ftrapv -fPIC -shared kern.c -o kern.so
mkdir out
"""
def run(h,betas):
    assert h=='nodeC'
    def ssh(cmd,**kw):
        return sp.run(['ssh','-o','ServerAliveInterval=20',h,cmd],check=True,**kw)
    files=sources()
    d=ssh("mktemp -d /tmp/latticecut.XXXXXXXXXX",capture_output=True,text=True).stdout.strip()
    assert re.fullmatch(r'/tmp/latticecut\.[a-zA-Z0-9]{10}',d)
    try:
        ssh('cd '+d+' && tar xzf -',input=files)
        cmd=env+"export BITS=512\n"
        for b in betas:
            if b=="1.05":
                cmd+="\n$p islice.py 1.05 out ./layer ./kern.so 8 2 9\n"
                continue
            x=format(2*Decimal(b),'f').rstrip('0').rstrip('.') if '.' in str(2*Decimal(b)) else str(2*Decimal(b))
            cmd+=f'''
echo node {b}
$p islice.py {x} out ./layer ./kern.so 8 2 10
$p islice.py {b} out ./layer ./kern.so 10 1 9
$p iboxes.py {b} out ./layer ./kern.so
$p -c 'import glob,base64,gzip;[print("data",f[4:],base64.b64encode(gzip.compress(open(f,"rb").read())).decode()) for f in sorted(glob.glob("out/*.json"))]'
rm out/*.json
'''
        if not betas: cmd+='echo configured\n'
        ssh('cd '+d+' && nice -n 12 bash -c '+shlex.quote(cmd))
    finally:
        ssh('rm -rf -- '+d+' && test ! -e '+d)
        print('cleaned',h,d)
def unpack():
    import gzip
    Path('inputs').mkdir(exist_ok=True)
    for f in sorted(Path('logs').glob('*.layer')):
        for l in f.read_text().splitlines():
            if l.startswith('data '):
                s,k,v=l.split(); assert re.fullmatch(r'[a-z0-9]+_[.0-9]+\.json',k)
                x=json.loads(gzip.decompress(b64decode(v)))
                x.pop('time',None)
                Path('inputs',k).write_text(json.dumps(x,sort_keys=True)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='unpack':unpack()
    else:run(sys.argv[1],sys.argv[2:])
