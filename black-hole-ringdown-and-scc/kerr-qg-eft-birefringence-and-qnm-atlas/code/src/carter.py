"""Symbolic metric proof. y=i v rationalizes the complex structure, an invertible
change over Q(i). All tensor component comparisons are rational identities."""
from verify import require
import sympy as s
import json,time,resource
from itertools import combinations,product
from functools import lru_cache
r,v,a=s.symbols('r v a')
z,b=r+v,r-v
S=z*b; D=r**2-2*r+a**2;Y=a**2+v**2
e=s.eye(4);tt,R,V,pp=[e[:,i] for i in range(4)]
T=tt-v*v*pp;B=tt-r*r*pp
sq=lambda x:x*x.T
wd=lambda x,y:x*y.T-y*x.T
g=(-D*sq(T)+Y*sq(B))/S+S*(sq(R)/D-sq(V)/Y)
q=(-sq(r*r*tt+pp)/D+sq(v*v*tt+pp)/Y+D*sq(R)-Y*sq(V))/S
H=z*(-wd(T,R)-wd(B,V));J=b*(-wd(T,R)+wd(B,V))
L=range(4); pairs=list(combinations(L,2)); counts={};start=time.time()
def clean(x):return s.cancel(s.together(x))
def check(name,x):
    f=clean(x)
    require(f==0, (name,f))
    counts[name]=counts.get(name,0)+1
def matrix(name,x):
    for w in x:check(name,w)
matrix("inverse",q*g-e)
def d(f,i):return f.diff(r if i==1 else v) if i in (1,2) else s.S.Zero
@lru_cache(None)
def low(i,j,k):return clean((d(g[i,j],k)+d(g[i,k],j)-d(g[j,k],i))/2)
@lru_cache(None)
def G(i,j,k):return clean(sum(q[i,t]*low(t,j,k) for t in L))
def cov(h,c,i,j):
    return d(h[i,j],c)-sum(G(n,c,i)*h[n,j]+G(n,c,j)*h[i,n] for n in L)
def dev(h,c,i,j):return cov(h,c,i,j)+g[c,i]*g[j,0]-g[c,j]*g[i,0]
for h in (H,J):
    for c,i,j in product(L,repeat=3):
        check("closed_plus_Killing",dev(h,c,i,j)+dev(h,i,c,j))
matrix("complex_structure",q*J*q*J-b**2*e)
matrix("conjugate_structure",q*H*q*H-z**2*e)
print('connection',time.time()-start,flush=True)
def Riem(i,j,k,l):
    return d(low(i,j,l),k)-d(low(i,j,k),l)+sum(low(t,i,l)*G(t,j,k)-low(t,i,k)*G(t,j,l) for t in L)
def piece(h,u,i,j,k,l):
    anti=(h[i,j]*h[k,l]+h[i,k]*h[l,j]+h[i,l]*h[j,k])/3
    return -3*(h[i,j]*h[k,l]-anti)/(2*u**5)-(g[i,k]*g[j,l]-g[i,l]*g[j,k])/(2*u**3)
for p,(i,j) in enumerate(pairs):
    for k,l in pairs[p:]:
        check("Riemann",Riem(i,j,k,l)-piece(H,z,i,j,k,l)-piece(J,b,i,j,k,l))
for i,j in product(L,repeat=2):
    check('Ricci',sum(q[k,l]*Riem(k,i,l,j) for k,l in product(L,repeat=2) if q[k,l]!=0))
print('curvature',time.time()-start,flush=True)
C=g*(sq(pp+v*v*tt)/Y-Y*sq(V))*g
# tensor identity modulo g for the null Hessian
for u,o in [(z,b),(b,z)]:
    f=u*u/2
    A=s.Matrix(4,4,lambda i,j:d(d(f,i),j)-sum(G(t,i,j)*d(f,t) for t in L))
    F=A-sq(g[:,0])+C/o**3
    matrix('null_Hessian',F-g*clean(F[1,1]/g[1,1]))
# screen without square roots. K(p) is expressed through the metric dual of p.
M=(q*J).applyfunc(clean)
grad=lambda f:s.Matrix([d(f,i) for i in L])
matrix("screen_energy",M.T*(-g[:,0])-b*grad(b))
matrix("screen_gradient",z*M.T*grad(z)+(r*r+v*v)*g[:,0]+2*g[:,3])
matrix("screen_Carter",M.T*C*M+b*b*C)
mat=grad(z)*grad(b).T*S
mat=(mat+mat.T)/2-(r*r+v*v)*sq(g[:,0])-g[:,0]*g[:,3].T-g[:,3]*g[:,0].T+(1-2*r/S)*C
matrix('velocity',mat-g*clean(mat[1,1]/g[1,1]))
mat=H*M
mat=(mat+mat.T)/2+2*C
matrix('screen_norm',mat-g*clean(mat[1,1]/g[1,1]))
# formal total derivative, clear denominators after reducing V Vbar
Z,Q,E,K,W,U,F=s.symbols('z zb E K W U F')
prod=E*W-K*(1-1/Z-1/Q)
raw=(7*W**2/Z**2-2*E*W-F**2-K/Q)/Z**7
red=K*((W/E)/Z**2*(7-8/Z-7/Q)-1+1/Z)/Z**7
der=(7*prod*W/Z**2-(E**2-K/Z**3)*W-E*(prod+F**2))/(E*Z**7)
check('ray_IBP',raw-red-der)
p=s.symbols('s');rho=p**2;chi=p*(3-rho)/2;impact=chi+p**3
pot=((r*r+chi**2)-chi*impact)**2-(r*r-2*r+chi**2)*(impact-chi)**2
for i,val in enumerate([0,0,6*rho**2]):check('light_ring',s.diff(pot,r,i).subs(r,rho)-val)
P=7*rho**2-30*rho+31
check('light_ring',red.subs({K:p**6,Z:rho,Q:rho,E:1,W:rho**2+2*chi**2-2*chi*impact})-p**6*P/rho**8)
dt=(rho**2+chi**2)*(rho**2+chi**2-chi*impact)/(rho**2-2*rho+chi**2)+chi*(impact-chi)
check('frequency',90*p**6*P/(rho**6*dt*impact)-180*(rho-1)*P/(p**11*(rho+3)**2))
check('frequency',576*p**12/(rho**8*dt*impact**3)-4608*(rho-1)/(p**11*(rho+3)**4))
print(counts)
json.dump(dict(checks=counts,domain='Q(r,v,a), y=i v; M=1',sympy=s.__version__,rss_KiB=resource.getrusage(0).ru_maxrss),open('carter.json','w'),indent=2)
