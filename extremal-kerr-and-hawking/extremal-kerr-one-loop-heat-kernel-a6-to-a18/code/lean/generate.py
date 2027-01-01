"""Produce Lean integer dot products with explicit common denominators."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
from pathlib import Path
from fractions import Fraction as Q
import math,json,sys
D=json.loads(Path(sys.argv[1]).read_text())
s=['import Laws','namespace KerrHeat','set_option maxHeartbeats 1500000',
   'set_option maxRecDepth 8192','-- Dot products after clearing denominators of the density and moment columns.']
mut=[]
for index,row in D.items():
    n=int(index)//2
    for k,name in enumerate(('scalar','weyl','photon')):
        def project(r):
            u,v,d=map(Q,r[2:5])
            return [u,-d/2,v-2*u][k]
        x=[project(t) for t in row['terms']]
        A=math.lcm(*(a.denominator for a in x))
        for j,f in enumerate(['p','q']):
            y=[Q(t[5+j]) for t in row['terms']]
            B=math.lcm(*(b.denominator for b in y))
            p=Q(row['coefficients'][name][j])
            lhs=' + '.join(f'({int(a*A)}) * ({int(b*B)})' for a,b in zip(x,y) if a*b) or '0'
            assert sum(a*b for a,b in zip(x,y))*Q(-math.factorial(n-3),16)==p
            key=f'{name}_{index}_{f}'
            start=f'theorem {key} : (-{math.factorial(n-3)} : ℤ) * ({lhs}) * {p.denominator} = '
            stop=f' * 16 * {A} * {B} := by decide +kernel'
            s.append(start+f'({p.numerator})'+stop)
            mut.append((key,start+f'({p.numerator+1})'+stop,'numerator +1'))
        p,q=row['coefficients'][name]
        op='>' if float(Q(p))/math.pi+float(Q(q))>0 else '<'
        s.append(f'theorem {name}_{index}_sign : ({p} : ℝ) / Real.pi + ({q}) {op} 0 := by\n  have h := Real.pi_pos\n  field_simp\n  linarith [Real.pi_gt_d6, Real.pi_lt_d6]')
s.append('end KerrHeat')
Path('Series.lean').write_text('\n'.join(s)+'\n')
Path('cases.json').write_text(json.dumps(mut,indent=2)+'\n')
