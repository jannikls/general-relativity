#!/usr/bin/env python3
"""Offline verification of the released tables, symbolic checks and proof receipts."""
import hashlib, importlib.util, json, os, re, subprocess, sys
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")
sys.dont_write_bytecode = True
os.chdir(Path(__file__).resolve().parent)
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def inventory():
    files = sorted(f for f in Path('.').rglob('*') if f.is_file() and f != Path('SHA256SUMS'))
    assert all(not f.is_symlink() for f in files)
    assert ''.join(f'{sha(f)}  {f}\n' for f in files) == Path('SHA256SUMS').read_text()
    print('PASS', len(files), 'files in the complete inventory')

def load(path):
    spec = importlib.util.spec_from_file_location('certificate', path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = m
    spec.loader.exec_module(m)
    return m

def formal():
    root = Path('formal')
    log = (root/'results.log').read_text()
    assert log.startswith('Lean (version 4.37.1,')
    for pkg in json.loads((root/'lake-manifest.json').read_text())['packages']:
        assert pkg['name']+' '+pkg['rev'] in log.splitlines()
    def source(name):
        p = root/name
        assert sha(p)+' '+str(name) in log.splitlines()
        return p.read_text()
    modules = json.loads((root/'lakefile.toml').read_text().split('roots = ')[1])
    assert [m for m in re.findall(r'^replaying (\w+)$',log,re.M)] == modules
    theorems, deps = set(), []
    for m in modules:
        s = source(m+'.lean')
        assert not re.search(r'\b(sorry|sorryAx|admit|native_decide|axiom|unsafe|implemented_by|extern)\b',s)
        ns = re.search(r'^namespace (\w+)',s,re.M)[1]
        names = re.findall(r'^theorem (\w+)',s,re.M)
        theorems.update(ns+'.'+n for n in names)
        if ns == 'Focusing':
            names += re.findall(r'^def (\w+)',s,re.M)
        deps.extend(ns+'.'+n for n in names)
    recorded = re.findall(r"^'(\w+\.\w+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)$",log,re.M)
    assert [n for n,a in recorded] == deps and len(deps)==144
    assert all(not a or set(a.split(', ')) <= {'Classical.choice','propext','Quot.sound'} for _,a in recorded)
    edits = []
    for f, rows in json.loads((root/'batches.json').read_text()).items():
        s = source(Path('tests')/f)
        if not rows:
            continue
        ns = re.search(r'^namespace (\w+)',s,re.M)[1]
        errors = [int(x) for x in re.findall('^tests/'+re.escape(f)+r':(\d+):\d+: error',log,re.M)]
        assert all(any(a<=i<=b for n,a,b in rows) for i in errors)
        for n,a,b in rows:
            line = next(i for i in errors if a<=i<=b)
            name = ns+'.'+n
            assert 'REJECT '+f+' '+str(line)+' '+name in log.splitlines()
            edits.append(name)
    assert log.count('\nREJECT ')==len(edits)==148 and set(edits)==theorems
    assert Counter(n.split('.')[0] for n in edits)==dict(Seed=47,Focusing=24,Polar=77)
    assert Counter(n.split('.')[0] for n in theorems)==dict(Seed=47,Focusing=24,Polar=67)
    assert log.endswith('PASS 138 proofs, 148 rejections\n')
    print('PASS Lean transcript, ten modules, 138 theorem dependencies, six definitions, 148 proof failures')

def panels(rows):
    d = {}
    for line in rows:
        if not line.startswith('0.'):
            continue
        s,l,j,n,h,x,*_ = line.split()
        lo,hi = map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-32',x).groups())
        assert lo<=hi and (s,l,j) not in d
        d[s,l,j] = lo,hi
    return d

def numerical():
    d = Path('crosscheck')
    nodes,part = load(d/'reduce.py').extract()
    assert nodes == (d/'nodes.txt').read_text() and part == (d/'panels.txt').read_text()
    files = ['inputs/reference.tsv','inputs/refine.tsv','evidence/arm.log','evidence/start/arm.log']
    orig = panels(line for p in files for line in (Path('polar')/p).read_text().splitlines())
    tube = load('strip/center_cert/check.py')
    strip = load('strip/cert/verify.py')
    for arch in ['arm','x86a','x86b']:
        def receipt(kind):
            log = (d/'evidence'/f'{kind}-{arch}.log').read_text()
            assert log.startswith('Darwin arm64' if arch=='arm' else 'Linux x86_64')
            assert log.rstrip().endswith('EXIT 0')
            return log
        a = receipt('intervals')
        assert a.count('PASS interval audit')==2
        assert a.count('PASS 1024 derivative and 1024 exterior sign boxes')==2
        assert all(f'{n} bits' in a for n in (256,512))
        s = receipt('seed')
        rows = re.findall(r'^B=(\S+)  coarse=(\S+) fine=(\S+)',s,re.M)
        assert len(rows)==len(set(t[0] for t in rows))==18 and s.count('core B=')==5
        for _,c,f in rows:
            assert min(Q(c),Q(f))>Q('1e-7') and abs(Q(c)-Q(f))<Q(f)/1000
        t = receipt('tube')
        rows = [r for r in t.splitlines() if r.startswith('PASS ')]
        assert len(rows)==28
        for i,bits in enumerate((256,512)):
            tube.audit(rows[14*i:14*i+14])
            assert f'COVER bits={bits} pieces=14 cells=209939 margin>1e-7' in t
        strip.trace(strip.read(d/'evidence'/f'strip-{arch}.json'),'3.6.0' if arch=='arm' else '3.0.1')
        values = [Q(x) for x in re.findall(r'last=\d+ sum=(\S+)',receipt('modes'))]
        assert len(values)==7 and abs(values[1])<Q('9e-19') and abs(values[0]-values[1])<Q('1e-19')
        for v,index in zip(values[1:5],(2,5,1,3)):
            _,l,h,_ = nodes.splitlines()[index].split()
            assert int(l)<v*10**32<int(h)
        assert Q('-.00736')<(values[-1]-values[-2])*500000<Q('-.00732')
        samples = panels(receipt('sample').splitlines())
        assert len(samples)==12
        for key,(l,h) in samples.items():
            a,b = orig[key]
            assert max(a,l)<=min(b,h),key
        print('PASS',arch,'intervals, seed convergence, two covers, independent modes and twelve panel overlaps')

def calculations():
    for path in ('seed/check_equations.py','seed/cert/check.py','strip/foundations/quantum_check.py',
                 'strip/foundations/center_check.py','strip/algebra.py','strip/cert/verify.py',
                 'strip/center_cert/check.py','polar/verify_all.py','crosscheck/identities.py','numbers/check.py'):
        print('Checking',path,flush=True)
        p = Path(path)
        res = subprocess.run([sys.executable,'-B',p.name],cwd=p.parent,check=True,stdout=subprocess.PIPE)
        if path=='polar/verify_all.py':
            assert res.stdout==(p.parent/'verification.log').read_bytes()
        print(res.stdout.decode().strip().splitlines()[-1])
if __name__=='__main__':
    inventory()
    formal()
    numerical()
    calculations()
    print('PASS all offline checks')
