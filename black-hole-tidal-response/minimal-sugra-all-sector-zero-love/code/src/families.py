"""Generate polynomial witnesses starting with the proposed rational maps, verify and emit Lean."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
import sympy as S
from pathlib import Path
r,b,s,L,l,P,J,K,T=S.symbols('r b s L l P J K T')
a=r-s; c=r-b; D=a*c; h=b-s
F=[
[6*a/(L*b*s*r)*((r*s+b*s-b*r)*P+c*(L*r*s+h*a)*J/L),
 3*a/(2*r)*(P-3*h*c*J/(L*b)),3*c/(L*b*r)*((2*b*r-b*s-2*r*s)*P-a*(L*b*r+2*c*h)*J/L),-c*P/(b*r)],
[2*D*a*J/(L*b*s*r),a*((b+2*s)*r-3*b*s)*P/(2*b*s*r**2),D*c*J/(L*b*r),c*((2*b+s)*r-3*b*s)*P/(3*b**2*s*r**2)],
[-6*a/(b*s)*(P-D*J/(L*r)),-3*D*J/(2*b*r),3*c/b*(P-D*J/(L*r)),D*J/(b*s*r)],
[-2*a/(b**2*s**2*r)*((b*r-b*s+r*s)*P-(b+s)*D*J/L),-D*(3*b*r-3*b*s+r*s)*J/(2*b**2*s*r**2),c*P/(b*r),D*(3*b-2*r)*J/(3*b**2*s*r**2)]]
scales=[2*L**2*b*s,6*L*b**2*s,2*L*b*s,6*L*b**2*s**2]
def d(f):return f.diff(r)+f.diff(P)*J+f.diff(J)*K+f.diff(K)*T
def jet(f):
    return [S.factor(r**(i+2)*g) for i,g in enumerate((f,d(f),d(d(f))))]
def eq(w,v,z,q):
    def e(u,o,i,j,C):return -D*u[2]-i*(r-j)*u[1]+(3*b*s+L*r*r-2*r*j)*u[0]+C*r*r*o[0]
    return [e(w,v,b,s,4),e(z,q,s,b,3*b*s),
        a*(12*b*s*q[1]-4*c*v[2]+4*(b-2*r)*v[1])+L*(3*b*s*w[0]+4*r**2*v[0]),
        c*(3*a*q[2]+3*(2*r-s)*q[1]-4*v[1])-3*L*(z[0]+r*r*q[0])]
u=D*K+(2*r-b-s)*J-L*P
v=D*T+2*(2*r-b-s)*K+(2-L)*J
def fmt(f):return str(f).replace('**','^')
header="""import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Basic.Real.Basic
set_option maxHeartbeats 6000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
namespace Audit
"""
root=Path('lean');root.mkdir(exist_ok=True)
def write(name,items):
    axioms=''.join('#print axioms '+q.split()[1]+'\n' for q in items)
    (root/(name+'.lean')).write_text(header+'\n'.join(items)+axioms+'end Audit\n')
def ring(name,params,a,b):
    return f'theorem {name} ({params} : ℝ) :\n    {fmt(a)} = {fmt(b)} := by\n  ring\n'
M=[];caps=[];tops=[]
for i,row in enumerate(F,1):
    m=[];out=[];xx=[]
    for j,f in enumerate(row):
        scale=scales[i-1]
        A=S.cancel(scale*f*r**2)
        assert S.denom(A)==1
        factor=[a,a,c,c][j]
        assert S.rem(A,factor,r)==0
        # exact two-end identity, leading plus polynomial of lower radial degree
        deg=3-j%2
        g=S.expand(A.subs({P:1,J:l/r}))
        assert S.denom(S.cancel(g*r))==1 and S.degree(S.expand(g*r),r)<=deg+1
        top=S.factor(g.coeff(r,deg))
        m.append(S.factor((top/scale).subs(L,l*(l+1))))
        label='wvzq'[j]+str(i)
        caps.append(ring('cap_'+label,'r b s L P J',A,factor*S.factor(A/factor)))
        tops.append(ring('source_'+label,'r b s L l',S.factor(A).subs({P:r,J:l}),top*r**(deg+1)+S.collect(S.expand(r*(g-top*r**deg)),r)))
        xx.append(jet(scale*f))
    M.append(m)
    syms=[[S.Symbol(n+str(k)) for k in range(3)] for n in 'wvzq']
    for j,(f,e) in enumerate(zip(eq(*xx),eq(*syms)),1):
        m2=S.factor(f.expand().coeff(T)/D)
        m1=S.factor((f-m2*v).expand().coeff(K)/D)
        assert S.expand(f-m1*u-m2*v)==0
        lines=[];names=[]
        for z,vals in zip(syms,xx):
            for name,val in zip(z,vals):
                if name in e.free_symbols:
                    lines.append('    let '+str(name)+' := '+fmt(val)+';')
                    names.append(str(name))
        proof=f'theorem residual_{i}_{j} (r b s L P J K T : ℝ)\n    (hu : {fmt(u)} = 0) (hv : {fmt(v)} = 0) :\n'+'\n'.join(lines)+'\n    '+fmt(e)+' = 0 := by\n  intro '+' '.join(names)+'\n  simp only ['+', '.join(names)+']\n  linear_combination ('+fmt(m1)+')*hu + ('+fmt(m2)+')*hv\n'
        out.append(proof)
    write('Radial'+str(i),out)
    print('family',i,'scale',scale,'cap, degree, four exact differential syzygies PASS')
write('Cap',caps);write('Sources',tops)
M=S.Matrix(M)
print('source rows',M)
det=S.factor(M.det(method='domain-ge'))
print('det',det)
assert S.cancel(det-3*l**2*(l-1)*(s-b)**4/(b**6*s**4*(l+1)**3))==0
print('tail det',S.factor(det.subs(l,-l-1)))
# Prove the determinant via 2 by 2 minors on polynomially scaled rows.
A=M.copy()
for i in range(4):
    sc=S.lcm([S.denom(f) for f in M.row(i)])
    print('row multiplier',sc)
    for j in range(4):A[i,j]=S.factor(M[i,j]*sc)
print(A)
from itertools import combinations
out=[];tot=0
for i,j in combinations(range(4),2):
    k,t=[n for n in range(4) if n not in (i,j)]
    pair=[]
    for n,x,y in [(0,i,j),(2,k,t)]:
        f=A[n,x]*A[n+1,y]-A[n,y]*A[n+1,x]
        out.append(ring('minor'+str(n)+str(x)+str(y),'b s l',f,S.factor(f)))
        pair.append(S.factor(f))
    tot+=(-1)**(1+i+j)*pair[0]*pair[1]
print('scaled determinant',S.factor(tot))
out.append(ring('laplace_sum','b s l',tot,S.factor(tot)))
write('Minors',out)
