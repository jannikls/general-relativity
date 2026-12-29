"""Local C++20 producer replay. No network or third-party Python packages required."""
import hashlib
import os
from pathlib import Path
import re
from fractions import Fraction
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
FLAGS = ['-std=c++20', '-pthread', '-Wall', '-Wextra', '-Werror', '-Iinclude']
LIBS = ['-lflint', '-lmpfr', '-lgmp']
BUILDS = [('g++', '-O2'), ('clang++', '-O1', '-fsanitize=address,undefined',
           '-ftrapv', '-fno-sanitize-recover=all', '-fno-omit-frame-pointer')]
HEADER = 'include/grproof/arb_core.hpp'
PRODUCERS = [HEADER, 'producers.cpp', 'shoot.hpp', 'axis.hpp', 'grid.hpp', 'kg_breather_cert.cpp']
REDUCER = [HEADER, 'kg3d_t4_cert.cpp', 'bounds.txt', 'jump.txt']
JOBS = ([f'r{k}{j}' for k in range(2) for j in range(3)] + ['a0','a1','b0','b1']
        + [f'{p}{i}' for p in 'sg' for i in range(48)] + ['cubic'])
GUARD = 'archived cpu=8 max_containers=48 image=ubuntu:24.04'
def digest(data):
    return hashlib.sha256(data).hexdigest()

def compile_lines():
    return ['build '+' '.join([compiler,*FLAGS,*options,'SOURCE',*LIBS,'-o','run'])
            for compiler,*options in BUILDS]

def local(exe,source):
    pref = os.environ.get('FLINT_PREFIX','/opt/homebrew')
    subprocess.run([os.environ.get('CXX','clang++'), *FLAGS, '-O0', '-isystem', pref+'/include', '-L'+pref+'/lib',
                    source,*LIBS,'-o',exe], cwd=ROOT, check=True,
                   env=dict(os.environ,CLANG_MODULE_CACHE_PATH=str(exe.parent/'cache')))
    return subprocess.run([exe], cwd=ROOT, capture_output=True)

MUTATIONS = [
    ('arcCost','50','44.30509','arc'),
    ('axisCost','70','68.65006','axis asymptote'),
    ('eulerCost','6','5.64916','Euler kernel'),
    ('qb','A("1e-6")','5.7857e-7','BVP'),
]

def rejection(row):
    name,_,threshold,message=row
    return f'PASS rejected {name} < {threshold} at "{message}" (exit 1)'


def branch_margin(job, stream):
    """E is an upper bound on a norm, not the measured value of the norm."""
    j=int(job[1])
    pattern = r'branch ' + str(j) + ''.join(' '+x+r' \[([^ ]+) \+/- ([^]]+)\]' for x in 'UYPZE')+r'\n'
    match = re.fullmatch(pattern,stream.decode('ascii'))
    if not match:
        raise ValueError('variation output format')
    bounds=[]
    for mid,rad in zip(*[iter(map(Fraction,match.groups()))]*2):
        if rad<0:
            raise ValueError('negative radius')
        bounds.append((mid-rad,mid+rad))
    if not (all(max(abs(a),abs(b))<Fraction('2e-6') for a,b in bounds[:2])
            and (j==0 or bounds[0][1]<-Fraction('1e-6'))
            and all((100000<a<=b<1000000) if j==1 else (-1000000<a<=b<-100000) for a,b in bounds[2:4])
            and 0<=bounds[4][0]<=bounds[4][1]<Fraction('1e-6')):
        raise ValueError('variation margin')
    print(stream.decode('ascii').strip(),flush=True)

def producer_check(names,exact=True):
    """Run each requested job with one worker in a temporary build tree."""
    import shutil
    with tempfile.TemporaryDirectory(prefix="radial-") as tmp:
        d=Path(tmp)
        for f in PRODUCERS:
            src=ROOT/f
            dest=d/f
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(src,dest)
        header=d/HEADER
        key='workers = std::min(count, workers);'
        s=header.read_text()
        if s.count(key)!=1:
            raise RuntimeError('worker count assignment')
        header.write_text(s.replace(key,'workers = std::min(count, size_t(1));'))
        archived={line.split()[1]:line.split()[5] for line in (ROOT/'producers.log').read_text().splitlines() if line.startswith("PASS ")}
        pref=os.environ.get('FLINT_PREFIX','/opt/homebrew')
        env=dict(os.environ,CLANG_MODULE_CACHE_PATH=str(d/'cache'),OMP_NUM_THREADS='1')
        for src,group in [('kg_breather_cert.cpp',['cubic']),('producers.cpp',JOBS[:-1])]:
            jobs=[j for j in group if j in names]
            if not jobs:
                continue
            exe=d/'run'
            subprocess.run([os.environ.get('CXX','clang++'),*FLAGS,'-O2','-isystem',pref+'/include','-L'+pref+'/lib',src,*LIBS,'-o',exe],cwd=d,env=env,check=True)
            for job in jobs:
                r=subprocess.run([exe,job],cwd=d,env=env,capture_output=True,check=True)
                if r.stderr or not r.stdout:
                    raise RuntimeError((job,r.stderr[:300]))
                if job in ('b0','b1'):
                    branch_margin(job,r.stdout)
                same=digest(r.stdout)==archived[job]
                if exact and not same:
                    raise RuntimeError(('historical hash differs',job,digest(r.stdout),archived[job]))
                print('PASS',job,'producer tests,', 'bytes identical' if same else 'different bytes',digest(r.stdout),flush=True)

if __name__=='__main__':
    if sys.flags.optimize:
        raise SystemExit('Use unoptimized Python')
    exact='--recompute' not in sys.argv
    names=[v for v in sys.argv[1:] if v!='--recompute']
    if names==['--all']:
        names=JOBS
    if not names or set(names)-set(JOBS):
        raise SystemExit('Supply --all or one or more identifiers from producers.log, e.g. cubic r00 g0 s0')
    producer_check(names,exact)
