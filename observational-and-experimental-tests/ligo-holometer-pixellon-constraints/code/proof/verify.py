"""Recheck the file and seven independent edits with a configured Lean 4.37.1."""
import hashlib, re, subprocess, tempfile
from pathlib import Path
src=Path('proof/Audit.lean').read_text()
names=re.findall(r'^theorem (\w+)',src,re.M)
assert len(names)==len(set(names))==21
assert not re.search(r'\b(sorry|axiom|admit|unsafe|sorryAx)\b',src)
cases=[
 ('zeta','≠ -(A*θ','≠ (A*θ',66),
 ('action','= -2*(-(3','= 2*(-(3',101),
 ('cutoff','2*A * ∑','-2*A * ∑',57),
 ('coeff','(N+1)/8','(N+1)/4',81),
 ('ir','/(1+x^2) ≤ x^2','/(1+x^2) ≥ x^2',119),
 ('s5','1.56e-49','1.56e-48',128),
 ('constraint','(h : -(k^2)*p = 0)','(h : -(k^2)*p = 1)',113)]
version=subprocess.check_output(['lean','--version'],text=True)
assert 'version 4.37.1,' in version
print(version.strip())
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'Audit.lean'
    p.write_text(src)
    print(hashlib.sha256(p.read_bytes()).hexdigest(),' Audit.lean')
    def check(file):
        return subprocess.run(['lean','-j2',file],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    base=check('Audit.lean')
    print(base.stdout)
    assert base.returncode==0 and 'sorry' not in base.stdout
    for name in names:
        hit=re.search("'Audit."+name+r"' depends on axioms: \[(.*?)\]",base.stdout)
        assert hit and set(hit[1].split(', ')) <= {'propext','Quot.sound','Classical.choice'}
    print('BASE_OK')
    for key,first,last,line in cases:
        assert src.count(first)==1
        q=p.with_name('Bad.lean')
        q.write_text(src.replace(first,last))
        row=check('Bad.lean')
        assert row.returncode==1 and re.search(f'Bad.lean:{line}:[0-9]+: error',row.stdout),row.stdout
        print('REJECT',key)
        print(hashlib.sha256(q.read_bytes()).hexdigest(),' Bad.lean')
        print(next(l for l in row.stdout.splitlines() if l.startswith(f'Bad.lean:{line}:')))
assert not p.parent.exists()
print('CLEANED')
