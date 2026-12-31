"""Verify the sealed file set and transcript consistency, with no network calls."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
from pathlib import Path
import hashlib, re
def get(path):
    return Path(path).read_text(encoding="utf-8")
def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
files={p.as_posix() for p in Path('.').rglob('*') if p.is_file()}-{'SHA256SUMS'}
lines=get('SHA256SUMS').splitlines()
sealed={p:h for h,p in (s.split('  ',1) for s in lines)}
assert len(files)==len(lines)==67 and files==set(sealed)
assert all(digest(p)==sealed[p] for p in files)
assert not Path('.lake').exists()
assert len(list(Path('weights').glob('*.txt')))==9
s=get('formal/Certificate.lean')
names=re.findall(r'^theorem (\w+)',s,re.M)
o=get('logs/formal.lean')
assert len(names)==len(set(names))==76 and 'Lean (version 4.37.1,' in o
assert not re.search(r'\b(axiom|admit|sorry|unsafe|native_decide|sorryAx)\b',s)
assert 'error:' not in o and 'warning:' not in o and 'sorryAx' not in o
assert re.findall(r"^'Penrose\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",o,re.M)==names
controls=get('logs/formal.controls')
assert 'Lean (version 4.37.1,' in controls and not re.search('error:|warning:',controls)
diag=get('logs/formal.mutants')
assert not re.search('unknown identifier|timeout|unexpected token|failed to synthesize|sorryAx',diag,re.I)
errors=[int(n) for n in re.findall(r':(\d+):\d+: error:',diag)]
mapping=get('logs/lean-mapping.log').splitlines()
assert len(mapping)==36 and len(errors)==19
for control,mutation in zip(mapping[:18],mapping[18:]):
    key=control.removesuffix(' control passed')
    assert key!=control and mutation.startswith(key+' ')
    a,b=map(int,key.split()[-1].split('-'))
    hits=[e for e in errors if a<=e<b]
    assert hits and mutation.endswith('rejected at '+str(hits))
stable={}
for node in ['studio','nodeb','nodec']:
    for job in ['profile','constants']:
        o=get('logs/'+node+'.'+job)
        assert f'Host {node} flint 3.6.0 python-flint 0.9.0' in o
        for b in [256,512]:
            assert o.count(job.upper()+' PASS '+str(b))==1
        if job=='profile':
            assert o.count('PSD/POS/left PASS')==18 and o.count('  kernel j ')==36
        if node!='studio':
            assert 'virtual KiB cap 1950000' in o
            assert int(re.search(r'maxrss_kib (\d+)',o)[1])<1950000
        data=[x.split(' seconds ')[0] for x in o.splitlines() if not x.startswith(('Host ','remote workspace','maxrss_kib','virtual KiB cap'))]
        assert stable.setdefault(job,data)==data
for job,tag in [('nodec.independent','Independent whole-axis proof PASS'),
                ('nodec.bounds','Exact-rational bounds PASS'),
                ('nodeb.jump','10 exact Kerr horizon and gap checks, including extreme PASS'),
                ('nodec.cpp','PASS 3 workers and main'),
                ('nodec.negative','21/21 intended numerical rejections PASS')]:
    assert get('logs/'+job).count(tag)==1
assert get('logs/nodec.guard').count('optimized execution blocked')==2
assert get('logs/nodec.negative').count('rejected at')==21
assert get('logs/nodec.negative').count('unchanged passed')==2
for k in ('w1','flux','hull'):
    o=get('logs/nodec.mutant-'+k)
    assert 'compiled' in o and 'probe exit 1, no PASS' in o
for p in Path('logs').iterdir():
    if p.name!='lean-mapping.log':
        assert get(p).count('remote workspace removed')==1
for p in Path('.').rglob('*.md'):
    for rel in re.findall(r'\]\(([^)]+)\)',get(p)):
        if not rel.startswith('https://'):
            q=(p.parent/rel).resolve()
            assert q.exists() and Path.cwd() in q.parents,rel
assert len(get('reproduction/numbers.tsv').splitlines())==2318
print(len(files),'hashes, 76 proofs, 18 changed blocks, 12 interval runs, 21 numerical and 3 geometry mutations, guard and links OK')

