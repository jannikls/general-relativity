"""Check the manifest, numerical records and formal reports."""
import verified
from pathlib import Path
import re, json, hashlib
root=Path(__file__).resolve().parents[1]
def read(n):return (root/n).read_text()
def digest(n):return hashlib.sha256((root/n).read_bytes()).hexdigest()
entries=read("SHA256SUMS").splitlines()
paths=set()
for line in entries:
    h,path=line.split("  ./",1)
    if path in paths or Path(path).is_absolute() or ".." in Path(path).parts or digest(path)!=h:
        raise ValueError(f"invalid manifest entry: {path}")
    paths.add(path)
inventory={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file()
           and p.name!='SHA256SUMS' and '__pycache__' not in p.parts}
if paths != inventory:
    raise ValueError(f"manifest coverage: {sorted(paths ^ inventory)}")
print(len(paths), 'verified files')
formal=read('lean/Weyl.lean')
names=re.findall(r'^theorem (\w+)',formal,re.M)
assert len(names)==len(set(names))==62
assert not re.search(r'\b(sorry|admit|axiom|native_decide)\b',formal)
accepted=read('evidence/accepted.log')
assert 'Lean (version 4.37.1' in accepted and 'sorryAx' not in accepted
for name in names:
    assert f"'Weyl.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]" in accepted
mut=read('evidence/mutations.log')
ids=re.findall(r'^REJECT (\d+) (\w+) .*error:',mut,re.M)
assert len(ids)==len(set(k for i,k in ids))==24 and 'all 24 mutations rejected' in mut
print('Lean 4.37.1, 62 accepted with axiom reports, 24 distinct proof rejections')
for name in ['variation','extract']:
    assert read('evidence/'+name+'.log').count('all tensor components and master residual vanish')==12
assert read('evidence/static.log').count('\n')==12
assert len(json.loads(read('src/operators.json')))==12
assert len(json.loads(read('src/kerr.json')))==12
print('tensor checks x12, extractions x12, statics x12, archived rotating tables x12')
assert names == re.findall(r'^#print axioms (\w+)',formal,re.M)
assert len(accepted.splitlines())==63
for f in verified.PINS: verified.checked(f,(root/'src'/f).read_bytes())
for name,n in [('spectrum',106),('joint',70),('screens',76)]:
    log=read('evidence/'+name+'.log')
    assert len(log.splitlines())==n
    if name!='screens':
        rounded=re.findall(r'^rounded (.*)$',log,re.M)
        assert len(rounded)==24 and rounded[:12]==rounded[12:]
        for row in rounded:
            assert '| '+' | '.join(row.split())+' |' in read('shifts.md')
assert read('evidence/spectral.log').count('\nmatch ')==24
assert read('evidence/reduction.log').count('operator matches')==12
assert read('evidence/bianchi.log').count('Bianchi + algebraic trace agrees')==12
assert read('evidence/data.log').count('vertices 6')==6
print('Full joint, spectrum, cross-checks and screens verified against manifest')
