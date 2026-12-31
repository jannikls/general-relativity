if not __debug__:
    raise SystemExit("Verification requires assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import re,csv,hashlib
root=Path('logs/kernel')
def read(k):return (root/(k+'.log')).read_text()
names=set()
for k in 'KerrCap SignedBounds Window KerrLift Finite Assembly Control Axioms Reject'.split():
    signature=hashlib.sha256(Path('lean',k+'.lean').read_bytes()).hexdigest()
    assert signature+'  '+k+'.lean' in read(k).splitlines()
    assert re.search(r'^Lean \(version 4\.37\.1,',read(k),re.M)
    if k!='Reject':
        assert 'accepted '+k in read(k).splitlines() and 'error:' not in read(k)
for k in ['KerrCap','SignedBounds','Window','KerrLift','Finite','Assembly','Control','Axioms']:
    s=Path('lean',k+'.lean').read_text()
    assert not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b',s)
    if k!='Control':
        names.update(k+'.'+n for n in re.findall(r'^theorem (\w+)',s,re.M))
deps=re.findall(r"^'([^']+)' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)", read('Axioms'),re.M)
assert len(names)==len(deps)==182 and set(n for n,v in deps)==names
for _,v in deps:assert set(v.split(', '))<={'','propext','Classical.choice','Quot.sound'}
errors=list(map(int,re.findall(r'^Reject.lean:(\d+):\d+: error:',read('Reject'),re.M)))
assert not re.search('unknown identifier|unexpected token|maximum number of errors',read('Reject'),re.I)
pairs=list(csv.DictReader(open('lean/pairs.tsv'),delimiter='\t'))
control=Path('lean/Control.lean').read_text().splitlines()
bad=Path('lean/Reject.lean').read_text().splitlines()
assert len(pairs)==len({p['name'] for p in pairs})==56
assert sum(s.startswith('theorem test_') for s in control)==56
for p in pairs:
    x,y=int(p['start']),int(p['end'])
    original='\n'.join(control[x-1:y]);mutant='\n'.join(bad[x-1:y])
    assert original.startswith('theorem test_'+p['name']+' ')
    assert original.replace(p['before'],p['after'],1)==mutant
    assert original.split(':=',1)[1]==mutant.split(':=',1)[1]
    assert original!=mutant and p['before'] in original and p['after'] in mutant
    assert any(x<=n<=y for n in errors),p
    print('control accepted, mutant rejected',p['name'],x,y)
assert all(any(int(p['start'])<=n<=int(p['end']) for p in pairs) for n in errors)
print(len(names),'checked declarations with standard axiom sets;',len(pairs),'paired mutation rejections;',len(errors),'diagnostics')
for k in ('Independent','AssertValid'):
    s=Path('lean',k+'.lean').read_bytes()
    out=read(k)
    assert hashlib.sha256(s).hexdigest()+'  '+k+'.lean' in out.splitlines()
    assert re.search(r'^Lean \(version 4\.37\.1,',out,re.M)
    if k=='Independent':
        good=s
        assert 'accepted Independent' in out.splitlines() and 'error:' not in out
        assert good.count(b'= false := by decide +kernel')==6
    else:
        assert good.replace(b'= false :=',b'= true :=')==s
        assert re.findall('^AssertValid.lean:([4-9]):[0-9]+: error: Tactic .decide. proved',out,re.M)==list('456789')
        assert out.count('is false')==6 and out.count(': error:')==6
print('6 independent invalidity controls and 6 kernel rejections')
