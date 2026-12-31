"""Coordinate variation of all 5D tensor equations. No multipole sampling."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
import sympy as S
from itertools import product, permutations
from functools import lru_cache as memo
r,c,b,s,p,L,lam,Y,J=S.symbols('r c b s p L lam Y J')
U=1-c*c
rt=S.sqrt(3)
F=1-s/r;G=1-b/r
g=[-F,G,1/(F*G),r*r/U,r*r*U]
I=range(5)
w,v,z,q=[S.Function(f)(r) for f in 'wvzq']
h=S.zeros(5)
h[0,4]=h[4,0]=p*w*U*J
h[1,4]=h[4,1]=rt*z*U*J
A=[v*Y,rt*p*q*Y,0,0,0]
def d(f,i=2):
    if i==2:return S.diff(f,r)
    if i==3:return S.diff(f,c)+J*S.diff(f,Y)+(2*c*J-L*Y)/U*S.diff(f,J)
    return 0
B=S.zeros(5);B[3,4]=-p; B[4,3]=p
a=S.Matrix(5,5,lambda i,j:d(A[j],i)-d(A[i],j))
inv=S.diag(*[1/f for f in g])
di=-inv*h*inv
assert (inv*h).trace()==0
@memo(None)
def C(k,i,j,e):
    return S.cancel(sum((di if e and not o else inv)[k,l]*(d(m[l,j],i)+d(m[l,i],j)-d(m[i,j],l)) for o,m in enumerate([S.diag(*g),h][:e+1]) for l in I)/2)
def R(i,j,e):
    return sum(d(C(k,i,j,e),k)-d(C(k,i,k,e),j)+sum(C(k,k,l,u)*C(l,i,j,e-u)-C(k,j,l,u)*C(l,i,k,e-u) for l in I for u in range(e+1)) for k in I)
T=B*inv*B.T
dt=a*inv*B.T+B*inv*a.T+B*di*B.T
stress=[2*T-S.diag(*g)*(inv*T).trace()/3,2*dt-h*(inv*T).trace()/3-S.diag(*g)*(di*T+inv*dt).trace()/3]
def red(f):
    n,D=S.fraction(S.together(f))
    return S.factor(S.rem(n,p**2-3*b*s/4,p)/D)
H=(r-s)*(r-b)
def ein(u,o,i,j):return -r**2*H*d(d(u))-i*r*(r-j)*d(u)+(3*b*s+L*r*r-2*r*j)*u+4*r*r*o
E=[ein(w,v,b,s),ein(z,3*b*s*q/4,s,b),
   (r-s)*(3*lam*b*s*d(q)-d(r*(r-b)*d(v)))+L*(3*b*s*w/(4*r)+r*v),
   (r-b)*(d(r*(r-s)*d(q))-4*lam*d(v)/3)-L*(z/r+r*q)]
for e in (0,1):
    for i in I:
        for j in range(i,5):
            out=R(i,j,e)-stress[e][i,j]
            pref=0
            if e and j==4 and i<2:pref=[p,rt][i]*U*J/(2*r**4)
            assert red(out-pref*E[i%2])==0,(i,j,red(out-pref*E[i%2]))
            if pref!=0:print('Einstein',i,j,'prefactor',pref,'residual zero')
    print('all 15 Einstein components at order',e,'pass')
    for i in I:
        ff=[inv*B*inv,inv*a*inv+di*B*inv+inv*B*di][e]
        div=sum(d(r*r*ff[j,i],j) for j in I)
        cs=sum(S.LeviCivita(i,j,k,l,m)*B[j,k]*(2*a[l,m] if e else B[l,m]) for j,k,l,m in permutations([z0 for z0 in I if z0!=i]))
        pref=[Y/(r-s),rt*p*Y/(r-b)][i%2] if e and i<2 else 0
        err=red(div+lam*cs/(2*rt)-pref*E[2+i%2])
        assert err==0,(i,err)
        if pref!=0:print('Maxwell',i,'prefactor',pref,'CS density',S.simplify(lam*cs/(2*rt)))
    print('all 5 Maxwell components at order',e,'pass')
