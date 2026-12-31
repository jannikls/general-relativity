"""Use unfactored equations from the rational projection, clear denominators
and common gcd. Generate a Lean implication for an independent subset."""
import sympy as s,json
from math import gcd,lcm
from functools import reduce
from pathlib import Path
src=json.load(open('logs/matrices.json'))
def primitive(row):
    d=lcm(*(int(s.denom(x)) for x in row))
    a=[int(x*d) for x in row]
    c=reduce(gcd,a) or 1
    return [x//c for x in a]
Q=[primitive([s.re(s.sympify(v)) for v in row]) for row in src['quotient']]
M=s.Matrix(Q)
piv=M.T.rref()[1]
assert len(piv)==10 and M[:,4].is_zero_matrix
Q=[Q[i] for i in piv]+[[0,0,0,0,1,0,1,0,0,0,0]]
D=s.Matrix(Q).det()
assert D
print('real rows',piv,'minor determinant',D)
print('coefficient matrix')
for row in Q:print(*row)
Path('logs/selected.json').write_text(json.dumps(Q)+'\n')
def equation(row):
    return ' + '.join('('+str(v)+') * x'+str(i) for i,v in enumerate(row) if v)+' = 0'
lines=['import Mathlib.Tactic.Linarith','import Mathlib.Basic.Real.Basic','set_option maxHeartbeats 6000000','theorem joint_kernel ('+' '.join('x'+str(i) for i in range(11))+' : ℝ)']
for i,row in enumerate(Q):lines.append(f'    (h{i} : {equation(row)})')
lines+=['    : '+' ∧ '.join('x'+str(i)+' = 0' for i in range(11))+' := by','  refine ⟨'+', '.join('?_ ' for _ in range(11))+'⟩','  all_goals linarith','#print axioms joint_kernel']
Path('lean/Joint.lean').write_text('\n'.join(lines)+'\n')
Path('logs/minor.txt').write_text(str(D)+'\n'+'\n'.join(' '.join(map(str,row)) for row in Q)+'\n')
