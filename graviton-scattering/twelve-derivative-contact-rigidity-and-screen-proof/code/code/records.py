"""Cross-file consistency checks in an extracted distribution."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import re,json
def read(p): return Path(p).read_text()
for p in Path('.').glob('*.md'):
    for path in re.findall(r'\]\(([^)#]+)',p.read_text()):
        if '://' not in path: assert Path(path).exists(),(p,path)
    assert p.read_text().count(r'\[')==p.read_text().count(r'\]')
    assert p.read_text().count(r'\(')==p.read_text().count(r'\)')
words=read('Graphs.md')
for n in (5,6):
    graph=json.loads(read(f'evidence/block_14_{n}_0.json'))['G']
    for g in graph[:2]:
        A=' '.join(str(i)+str(j) for h,i,j in g if h==0)
        line=next(t for t in words.splitlines() if A in t)
        B=[str(i)+str(j) for h,i,j in g if h==1]
        assert all('B_{'+v+'}' in line for v in B)
        if len(set(B))<len(B): assert '^2' in line
print('four surviving graph representatives agree with raw edges')
it=iter(read('evidence/minors.txt').split())
items={}
for k in it:
    n=int(next(it)); det=int(next(it))
    assert det and k not in items
    items[k]=(n,'+' if det>0 else '-')
    for _ in range(n*n): int(next(it))
assert len(items)==118
for h in ('arm','capped','x86'):
    data=read('evidence/arb_'+h+'.log')
    assert data.count('PASS ')==2
    for p in (256,512):
        entries=re.findall(r'^'+str(p)+r' (\S+) dim=(\d+) sign=(.) ratio=',data,re.M)
        assert len(entries)==118
        assert {k:(int(n),s) for k,n,s in entries}==items
print('708 signed Arb records match exact manifest by label, size and sign')
proofs=re.findall(r'^theorem (\w+)',read('lean/Penrose.lean'),re.M)
log=read('evidence/lean.log')
assert re.findall(r"^'Ray\.(\w+)'",log,re.M)==proofs and len(proofs)==122
assert not re.search('error:|warning:|sorryAx',log)
for row in re.findall(r'axioms: \[(.*?)\]',log):
    assert set(row.split(', '))<={'Classical.choice','propext','Quot.sound'}
edits=[r.split('|') for r in read('lean/changes.tsv').splitlines()]
expected={r[0] for r in edits}
lines=read('evidence/mutations.lean.txt').splitlines()
errors=re.findall(r'^Negative.lean:(\d+):\d+: error: omega',read('evidence/mutations.log'),re.M)
where={int(i) for i in errors}; seen=set()
for k,line in enumerate(lines,1):
    if line.startswith('theorem '): name=line.split()[1]
    if k in where: seen.add(name)
assert len(where)==33==len(edits) and seen==expected and seen.issubset(proofs)
print('122 axiom reports, allowed dependencies only, 33 distinct targeted rejections')
