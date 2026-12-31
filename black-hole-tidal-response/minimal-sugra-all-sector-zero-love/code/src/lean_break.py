"""Generate each Frobenius step for a unit w tide, including the resonant obstruction."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
from pathlib import Path
src=Path('breaker.py').read_text()
exec(src[:src.index('for l in (')])
C=[S.eye(4)[:,0]]
p=pencil(2)
M=[p.applyfunc(lambda q:q.coeff(t,k)) for k in range(3)]
def fmt(z):return str(z).replace('lambda','g').replace('**','^')
out='import Mathlib\nnamespace Audit\nset_option maxHeartbeats 1500000\n'
names=[]
for j in range(1,6):
    F=sum((M[k].subs(n,2-j+k)*C[j-k] for k in range(1,min(2,j)+1)),S.zeros(4,1))
    w=j*(5-j) if j<5 else 5
    R=(-F/w).applyfunc(S.factor)
    C.append(R)
    for i in range(4):
        if not F[i]:continue
        name='frobenius_'+str(j)+'_'+'wvzq'[i]
        names.append(name)
        out+='theorem '+name+' (b s g : ℝ) :\n  '+str(w)+'*('+fmt(R[i])+') + ('+fmt(F[i])+') = 0 := by ring\n'
assert S.expand(R[0]+3*b**3*s**2*(1-u*u)/20)==0
for val in ('0','1/2'):
    name='broken_'+val.replace('/','_')
    names.append(name)
    out+=f'theorem {name} (b s : ℝ) (hb : b>0) (hs : s>0) : -(3:ℝ)/20*b^3*s^2*(1-({val})^2) < 0 := by\n  have h : (0:ℝ) < 1-({val})^2 := by norm_num\n  have k : (0:ℝ) < 3/20*b^3*s^2*(1-({val})^2) := by positivity\n  linarith\n'
Path('lean/Breaker.lean').write_text(out+''.join('#print axioms '+n+'\n' for n in names)+'end Audit\n')
