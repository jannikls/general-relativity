"""Generate real linear kernel implications for the exact contact witnesses.
For full rank, a square row subset is enough. For deficient positive rank
prove both directions against every distinct coefficient row."""
from pathlib import Path
import json,ast
from math import gcd
from sympy import Matrix
data=json.loads(Path('logs/contact.json').read_text())
out=['import Mathlib.Basic.Real.Basic','import Mathlib.Tactic.Linarith','set_option maxHeartbeats 5000000','namespace Contact']
proofs=[]
def expr(row):
    d=gcd(*row) or 1
    return (' + '.join('('+str(v//d)+')*x'+str(i) for i,v in enumerate(row) if v) or '(0:ℝ)')+' = 0'
def generate(name,rows,rank,d):
    if not rank:
        assert not rows
        return
    M=Matrix(rows)
    piv=list(M.T.rref()[1])
    assert len(piv)==rank
    sub=M[piv,:]
    if rank==d:assert sub.det()
    args=' '.join(('x' if any(r[i] for r in rows) else '_x')+str(i) for i in range(d))
    out.append('theorem '+name+' ('+args+' : ℝ)')
    for j,k in enumerate(piv):out.append('    (h'+str(j)+' : '+expr(rows[k])+')')
    equations=['x'+str(i)+' = 0' for i in range(d)] if rank==d else [expr(row) for row in rows]
    if rank<d:assert rank==1
    out.append('    : '+' ∧\n      '.join(equations)+' := by')
    if len(equations)>1:out.append('  refine ⟨'+', '.join('?_ ' for _ in equations)+'⟩')
    out.append('  all_goals linarith' if len(equations)>1 else '  linarith')
    proofs.append(name)
counts={}
for key,f in data.items():
    w,a,b,N=ast.literal_eval(key);d,r,l,h=f['ranks'];assert h==d
    for label,field,rank in [('generic','genericRows',d),('pp','ppRows',r),('plane','planeRows',l),('hard','hardRows',0 if b else h)]:
        generate(f'{label}_{w}_{a}_{b}',f[field],rank,d)
    mult=2 if a!=b else 1
    counts.setdefault(w,[[],[],[]])
    for terms,add in zip(counts[w],['('+' + '.join('('+str(z)+')' for z in f['euler'])+')',str(r),str(l)]):
        terms.append(str(mult)+'*'+add)
for w,tab in counts.items():
    name='aggregate_'+str(w)
    expected={8:[3,3,3],10:[7,1,1],12:[19,6,3],14:[43,8,1]}[w]
    eqs=['('+'+'.join(row)+' : ℤ) = '+str(total) for row,total in zip(tab,expected)]
    out.append('theorem '+name+' : '+' ∧\n    '.join(eqs)+' := by decide')
    proofs.append(name)
out.append('end Contact')
out.extend('#print axioms Contact.'+name for name in proofs)
Path('lean/Contact.lean').write_text('\n'.join(out)+'\n')
print(len(proofs),'theorems')
