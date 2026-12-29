"""Offline transcript check, with optional fresh C++ and exact algebra replay."""
if not __debug__:
    raise SystemExit("Unoptimized Python required")
import argparse
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
REC = ROOT / 'records'
CXX = 'spin2_gen4_cert.cpp'
sys.dont_write_bytecode = True

def check(ok, why):
    if not ok:
        raise RuntimeError(why)

def digest(data):
    return sha256(data).hexdigest()

def run(args, cwd=ROOT, stdin=None):
    p = subprocess.run(args, cwd=cwd, input=stdin, capture_output=True)
    check(p.returncode == 0 and not p.stderr, (args, p.returncode, p.stderr[-2500:]))
    return p.stdout

def inventory():
    names = []
    for p in ROOT.rglob('*'):
        check(not p.is_symlink(), p)
        if p.is_file() and p != ROOT/'SHA256SUMS' and '__pycache__' not in p.parts:
            names.append(p.relative_to(ROOT).as_posix())
    expected = ''.join(digest((ROOT/n).read_bytes())+'  '+n+'\n' for n in sorted(names))
    check((ROOT/'SHA256SUMS').read_text() == expected, 'code inventory')
    print('PASS code inventory', len(names))

def slabs():
    data = (REC/'records.log').read_text()
    rows = re.findall(r'^peak (\d+) ([\d.]+) ([\d.]+) slope \[(\d+),(\d+)\]e-4 curvature \[(-?\d+),(-?\d+)\]e-6 inclusion=inner-half$',data,re.M)
    prof = [re.findall('"([^"]+)"',x) for x in (ROOT/'tube.inc').read_text().splitlines()]
    check(len(rows)==len(prof)==131, 'slab count')
    left = '0'
    slopes, curv = [], []
    for i, (n,a,b,x,y,z,w) in enumerate(sorted(rows,key=lambda a:int(a[0]))):
        check(int(n)==i and a==left and Decimal(a)<Decimal(b), 'gap')
        check(len(prof[i])==32 and prof[i][:2]==[a,b], 'predictor interval')
        check(0<int(x)<=int(y) and int(z)<=int(w)<0, 'peak test')
        slopes.extend([int(x),int(y)])
        curv.append(int(w))
        left = b
    check((left,min(slopes),max(slopes),max(curv))==('1',105,1279,-391), 'peak bounds')
    check('joins 130/130 anchors 2/2' in data, 'joins')
    for n, low, high in [(1,'.972363075','.972363152'),(2,'.993717911','.993717928')]:
        for s, sign in [(Fraction(low),-1),(Fraction(high),1)]:
            p = next(p for p in prof if Fraction(p[0])<=s<=Fraction(p[1]))
            a,b,*c = map(Fraction,p)
            t = (2*s-a-b)/(b-a)
            g = sum(x*t**j for j,x in enumerate(c[2::3]))-sign*Fraction(1,10**10)
            check(0<2*g<n and sign*((2*g)**2-(1-s)*(n-2*g)**2)>0,'crossing')
    print('PASS 131 contiguous slabs, 130 joins, both anchors, slope and curvature signs, two crossings')

def records():
    data = (REC/'records.log').read_bytes()
    check(digest(data)=='686c1cf66251f33a325fe916eb5ff0cef245a723c459d5b32a430ae6ef53e63e','native digest')
    parts = []
    for line in (REC/'shards.tsv').read_text().splitlines():
        n,size,h = line.split()
        out,data = data[:int(size)],data[int(size):]
        check(int(n)==len(parts) and len(out)==int(size) and digest(out)==h,'shard '+n)
        parts.append(out)
    check(len(parts)==34 and not data, 'shard boundaries')
    geo = [re.match(rb'geometry (\d+) leaves (\d+)\n',x) for x in parts[:33]]
    check(all(g and int(g[1])==i and int(g[2])>0 for i,g in enumerate(geo)) and sum(int(g[2]) for g in geo)==868,'geometry')
    check(b'constant-shift floor 0.58722635 upper 0.58722640' in parts[33],'energy')
    check(b'convex test ' in parts[0] and b'2 certified leaves 57' in parts[2] and b'3 certified leaves 42' in parts[3],'mass')
    check(re.findall(rb'sign=([+-]) u and rescaled slope',parts[1])==[c.encode() for c in "-+-+++"],'shoots')
    check(parts[33].count(b' 1 leaves\n')==8, 'Bernstein tests')
    m = re.search(rb'endpoint gamma \[(\d+),(\d+)\]e-41 mass \[(\d+),(\d+)\]e-41',parts[33])
    a,b,c,d = map(int,m.groups())
    check((a,b-a,c,d-c)==(7419915730553636728800887013863108665340,1,40073336473154910586920996688204028722297,1),'endpoint')
    raw = (REC/'raw.log').read_bytes()
    check(digest(raw)=='42afe1ad798f80d19caf21db11c6905253e8b9de545f0f0e2713d51363452f63' and raw.count(b'Generic FP PASS')==10 and raw.endswith(b'All exact checks PASS\n'),'algebra')
    check(run([sys.executable,'-B','witness.py'])==(REC/'witness.log').read_bytes(),'rational witness')
    print('PASS 34 archived parts, 868 geometry leaves, rational obstruction, 99 outer mass leaves, six shots, limiting intervals and symbolic transcript')
    slabs()
    return parts

def refusal():
    tests = 0
    for script in sorted(ROOT.glob('*.py')):
        for opt in ('-O','-OO'):
            p = subprocess.run([sys.executable,'-B',opt,script],capture_output=True,timeout=10)
            check(p.returncode==1 and p.stderr==b'Unoptimized Python required\n' and not p.stdout, (opt,script))
            tests += 1
    print('PASS -O and -OO refusals',tests)

def full(parts):
    os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',
        NUMEXPR_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',
        ASAN_OPTIONS='halt_on_error=1:detect_leaks=1',UBSAN_OPTIONS='halt_on_error=1:print_stacktrace=1')
    compiler = os.environ.get('CXX','g++')
    print(platform.system(),platform.machine(),sys.version.split()[0],run([compiler,'--version']).decode().splitlines()[0])
    print(run([sys.executable,'-B','-c','import flint,sympy,numpy; print(flint.__version__,sympy.__version__,numpy.__version__)']).decode().strip())
    with tempfile.TemporaryDirectory() as work:
        d = Path(work)
        py = [sys.executable,'-B']
        run(py+[ROOT/'barriers.py'],cwd=d)
        check((d/'barriers.inc').read_bytes()==(ROOT/'spherical_bounds.inc').read_bytes(),'Bernstein regeneration')
        for script,log in [('angular','angular'),('crossings','crossings'),('algebra','raw')]:
            data = run(py+[script+'.py'])
            check(data==(REC/(log+'.log')).read_bytes(),script)
            print('PASS regenerated',log,len(data),digest(data))
        src = (ROOT/CXX).read_text()
        key = 'void joins(){\n    Precision p(120);'
        check(src.count(key)==1 and 'Precision prec(96);' in src,'join convention')
        (d/'same.cpp').write_text(src.replace(key,key.replace('120','96')))
        for label,flags in [('release',['-O2']),('sanitized',['-O1','-fsanitize=address,undefined','-ftrapv','-fno-sanitize-recover=all','-fno-omit-frame-pointer','-no-pie'])]:
            def build(source):
                run([compiler,'-std=c++20','-Wall','-Wextra','-Werror','-pthread','-Iinclude','-I.',*flags,
                     source,'-o',d/'solver','-lflint','-lmpfr','-lgmp'])
            print(label,*flags)
            build(CXX)
            buf = bytearray()
            for i,part in enumerate(parts):
                out = run([d/'solver',str(i)])
                check(out==part,(label,i))
                buf.extend(out)
                print(label,i,len(out),digest(out))
            print('PASS',label,len(buf),digest(buf))
            build(d/'same.cpp')
            out = run([d/'solver','33'])
            check(out==parts[33],'same precision joins')
            print('PASS',label,'96-bit joins 130/130 anchors 2/2',digest(out))
            build('tilt.cpp')
            out = run([d/'solver'])
            check(out==(REC/'tilt.log').read_bytes(),'tilt and horizon ranges')
            print('PASS',label,'horizon ranges',digest(out))

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='resource-intensive mathematical replay on a prepared compute host')
    args = parser.parse_args()
    inventory()
    refusal()
    parts = records()
    if args.full:
        full(parts)
    print('PASS full computational replay' if args.full else 'PASS offline checks only. Use --full for a fresh computation.')
