"""Produce wrong signs and closed real counterinstances. Run on a numerical host."""
from pathlib import Path
import re, sys, hashlib
root=Path(sys.argv[1])
s=(root/'Bands.lean').read_text()
names=re.findall(r'^theorem (\w+)',s,re.M)
if len(set(names))!=len(names) or len(names)<90:raise SystemExit(1)
mut=['import Mathlib','namespace Mutants']
witness=['import Mathlib','namespace Disproofs']
edits=[]
pattern=r'^theorem (\w+) \(([\w ]+) : ℝ\) : (.+) = (.+) := by ring$'
for name,vs,lhs,rhs in re.findall(pattern,s,re.M):
    if not any(c in rhs for c in '+-'):continue
    values={v:i+2 for i,v in enumerate(vs.split())}
    def at(s):return re.sub(r'\b[A-Za-z]+\b',lambda m:'(%d:ℝ)'%values[m.group()],s)
    wrong=re.sub('[+-]',lambda m:'+' if m.group()=='-' else '-',rhs,count=1).lstrip('+')
    mut.append(f'theorem {name} ({vs} : ℝ) : {lhs} = {wrong} := by ring')
    witness.append(f'theorem {name} : {at(lhs)} ≠ {at(wrong)} := by norm_num')
    edits.append(f'{len(mut)}\t{name}\t{rhs}\t{wrong}')
for fn,data in [('Mutants.lean',mut+['end Mutants']),('Disproofs.lean',witness+['end Disproofs']),('edits.tsv',edits),
                ('Axioms.lean',['import Bands']+['#print axioms KN.'+name for name in names])]:
    b=('\n'.join(data)+'\n').encode()
    (root/fn).write_bytes(b)
    print(hashlib.sha256(b).hexdigest(),fn)
print('theorems',len(names),'changed signs',len(edits))

