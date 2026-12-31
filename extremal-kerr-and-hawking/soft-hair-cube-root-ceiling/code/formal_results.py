"""Compare the names, hashes, axiom lists and error locations in the recorded proof run."""
from pathlib import Path
import ast,hashlib,re
if not __debug__:raise SystemExit('Enable assertions')
base=Path(__file__).resolve().parent
s=(base/'evidence/formal.log').read_text()
assert 'Lean (version 4.37.1,' in s
assert 'mathlib 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf' in s
def read(name):
    f=base/'lean'/name
    assert name+' '+hashlib.sha256(f.read_bytes()).hexdigest() in s
    return f.read_text()
read('check.py')
for module,namespace,n,k in [('Coupled','Coupled',30,30),('Poisson','Poisson',24,17),('SoftMemory','SoftMemory',18,7),('Ceiling','Memory',30,11)]:
    src=read(module+'.lean')
    assert not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide)\b',src)
    names=re.findall(r'^theorem (\w+)',src,re.M)
    axioms=re.findall(r"^'"+namespace+r"\.(\w+)' depends on axioms: \[(.*?)\]",s,re.M)
    assert len(axioms)==len(names)==n
    assert set(name for name,v in axioms)==set(names)
    assert all(set(v.split(', '))<={'propext','Quot.sound','Classical.choice'} for name,v in axioms)
    bad=read('Neg'+module+'.lean').splitlines()
    report=ast.literal_eval(re.search('^REJECTIONS '+module+' (.+)$',s,re.M)[1])
    assert len(report)==k and set(report)<={x for x in names}
    for name,errors in report.items():
        first=bad.index('namespace Mut_'+name)+1
        last=bad.index('end Mut_'+name)+1
        assert errors and all(first<line<last for line in errors)
    assert f'PASS {module} {n} checked {k} mutants rejected' in s
    print(module,n,'proof reports and',k,'localized rejections verified')
