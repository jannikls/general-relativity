"""Independent coordinate calculation on the physical metric. No conformal-weight shortcut."""
from functools import cache
from itertools import product
import sympy as sp
from sympy import symbols, Matrix, Rational as Q, cancel, diff
W,n=symbols('w n')
H,h1,h2,h3,h4=symbols('H H1 H2 H3 H4')
O,o1,o2,o3,o4=symbols('O O1 O2 O3 O4')
E,P=symbols('E P')
rder={H:h1,h1:h2,h2:h3,h3:h4,O:o1,o1:o2,o2:o3,o3:o4,E:-2*n*P,P:2*n*E}
I=range(4)
@cache
def partial(i,x):
 if i==1:return diff(x,W)
 if i==3:return sum(diff(x,j)*rder[j] for j in x.free_symbols if j in rder)
 return sp.S.Zero
# q and eta are covariant tensors in the (u,w,phi,r) chart.
q=Matrix([[-W**2,1,0,0],[1,0,0,0],[0,0,0,0],[0,0,0,0]])
eta=Matrix([-2*n*W,0,1,0])
fiber=H*eta*eta.T
rad=sp.diag(0,0,0,1/H)
g=O**2*(q+fiber+rad)
v=g.inv().applyfunc(cancel)
pairs=list(product(I,repeat=2))
nz=[(i,j) for i,j in pairs if v[i,j]!=0]
@cache
def Gamma(i,j,k):
 return cancel(sum(v[i,t]*(partial(j,g[t,k])+partial(k,g[t,j])-partial(t,g[j,k])) for t in I)/2)
@cache
def curvature(i,j,k,l):
 return cancel(partial(k,Gamma(i,l,j))-partial(l,Gamma(i,k,j))+
               sum(Gamma(i,k,t)*Gamma(t,j,l)-Gamma(i,l,t)*Gamma(t,j,k) for t in I))
ric=Matrix(4,4,lambda i,j:cancel(sum(curvature(t,i,t,j) for t in I)))
scalar=cancel((v*ric).trace())
A=((ric-g*scalar/6)/2).applyfunc(cancel) # Schouten
upper=(v*ric*v).applyfunc(cancel)
@cache
def Weyl(i,j,k,l):
 return cancel(sum(g[i,t]*curvature(t,j,k,l) for t in I)-g[i,k]*A[j,l]+g[i,l]*A[j,k]+g[j,k]*A[i,l]-g[j,l]*A[i,k])
@cache
def deriv(k,i,j):
 return cancel(partial(k,A[i,j])-sum(Gamma(t,k,i)*A[t,j]+Gamma(t,k,j)*A[i,t] for t in I))
@cache
def cotton(i,c,j):
 # contracted differential Bianchi identity
 return cancel(deriv(c,i,j)-deriv(i,c,j))
def bach(i,j):
 div=0
 for c,k in nz:
  div+=v[c,k]*(partial(k,cotton(i,c,j))-sum(Gamma(t,k,i)*cotton(t,c,j)+
         Gamma(t,k,c)*cotton(i,t,j)+Gamma(t,k,j)*cotton(i,c,t) for t in I))
 return cancel(div+sum(upper[c,k]*Weyl(i,c,j,k) for c,k in pairs)/2)
def zero(x,why):
 if cancel(x)!=0:raise ValueError((why,sp.factor(x)))
def check():
 B=Matrix(4,4,bach)
 zero((v*B).trace(),'trace')
 # Read B2 from the rr component with trace removed, before specifying the ODEs.
 computed=sp.factor(-12*H*O**2*B[3,3])
 b2=h1*h3-h2**2/2+10*n**2*h1**2+2*(4*n**2*H-1)**2
 printed=h1*h3-h2**2/2+2*n**2*(5*h1**2+16*n**2*H-8)+2
 zero(computed-b2,'B2')
 zero(printed-computed-16*n**2*(1-H)*(2*n**2*H-1),'difference')
 T=6*(H*o2+h1*o1)+O*(h2-2*n**2*H+2)
 C=b2+3*(O*o1*h1+3*o1**2*H+O**2*(1-n**2*H))
 D=h4+20*n**2*h2-16*n**2+64*n**4*H+3*(O*o2-2*o1**2-n**2*O**2)
 zero(partial(3,C)-h1*D-3*o1*T,'propagation')
 zero(O**3*scalar+T,'scalar')
 X=O**2*(ric-4*B)
 full=-(C+H*D)*q/3+(C/3+2*H*D/3-O*T/2)*fiber+(C/3-O*T/2)*rad
 for i,j in pairs:zero(X[i,j]-full[i,j],(i,j))
 zero(Matrix([[-Q(1,3),-H/3,0],[H/3,2*H**2/3,-H*O/2],[1/(3*H),0,-O/(2*H)]]).det()-H*O/9,'rank')
 F=Matrix([[0,-E,0,2*n*W*P],[E,0,0,0],[0,0,0,-P],[-2*n*W*P,0,P,0]])
 Fu=(v*F*v).applyfunc(cancel)
 stress=O**2*(2*F*v*F.T-g*sum(F[i,j]*Fu[i,j] for i,j in pairs)/2)
 for i,j in pairs:zero(stress[i,j]-(E**2+P**2)*(fiber+rad-q)[i,j],'Maxwell stress')
 for i in I:zero(sum(partial(j,cancel(O**4*Fu[j,i])) for j in I),'divergence')
 for i,j,k in product(I,repeat=3):
  zero(partial(i,F[j,k])+partial(j,F[k,i])+partial(k,F[i,j]),'closure')
 # Evaluate on the whole NHEK arc with t=tan(r). Its vacuum B2 vanishes.
 t=symbols('t')
 vals={H:(1-t**2)/(1+t**2)**2,n:1}
 for j,k in [(H,h1),(h1,h2),(h2,h3)]:vals[k]=cancel((1+t**2)*diff(vals[j],t))
 zero(b2.subs(vals),'Kerr')
 zero(printed.subs(vals).subs(t,1)+16,'axis')
 print('SymPy',sp.__version__,'physical Bach 16/16, trace, rank, propagation, Maxwell 16/16')
 print('B2 =',computed)
 print('v1 minus required =',sp.factor(printed-computed))
 print('NHEK axis limit of v1 B2 = -16')
if __name__=='__main__':check()
