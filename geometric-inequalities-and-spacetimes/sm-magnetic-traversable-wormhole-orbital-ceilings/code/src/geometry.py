import sympy as s,resource
from fractions import Fraction as Fr
from pathlib import Path
from math import comb,log2
print(s.__version__)
r,a,b,m,eps,t=s.symbols('r a b m eps tau',positive=True)
N=s.Function('N')(r); f=s.Function('f')(r); u=s.symbols('u')
x=(t,r,u,s.Symbol('phi'))
g=s.diag(-N**2*f,1/f,r**2,r**2*s.sin(u)**2)
def Christ(i,j,k):
 return s.cancel((g[i,k].diff(x[j])+g[i,j].diff(x[k])-g[j,k].diff(x[i]))/(2*g[i,i]))
G=[[[Christ(i,j,k) for k in range(4)] for j in range(4)] for i in range(4)]
def K(i,j):
 if i==j:return s.Integer(0)
 return s.simplify((G[i][j][j].diff(x[i])-G[i][i][j].diff(x[j])+sum(G[i][i][k]*G[k][j][j]-G[i][j][k]*G[k][i][j] for k in range(4)))/g[j,j])
curv=[[K(i,j) for j in range(4)] for i in range(4)]
Ric=list(map(sum,curv));R=sum(Ric);W=s.simplify(curv[2][3]-(Ric[2]+Ric[3])/2+R/6)
# K_G = r_ext = 1, flux sqrt(2), F^2 = 4/r^4
L=s.expand(N*r**2*(R/2-r**(-4)+eps*(a*16/r**8+b*8*W/r**4)))
def EL(v):return s.simplify(sum((-1)**i*s.diff(L.diff(s.diff(v,r,i)),r,i) for i in range(3)))
h=s.Function('h')(r);n=s.Function('n')(r);base=1-m/r+1/r**2
def var(v):
 L0=EL(v).subs({N:1+eps*n,f:base+eps*h}).doit()
 assert s.simplify(L0.subs(eps,0))==0
 return s.simplify(L0.diff(eps).subs(eps,0))
A,B=var(N),var(f)
dh=s.cancel(s.integrate(A.subs(h,0).doit(),r)/r)
dn=s.cancel(s.integrate(-B.subs(n,0).doit()/r,r))
print('h,n',s.expand(dh),dn)
assert all(s.simplify(v.subs({h:dh,n:dn}).doit())==0 for v in (A,B))
f1=base+eps*dh
mh=s.solve(f1,m)[0]
tau=s.cancel(((1+eps*dn)*f1.diff(r)).subs(m,mh))
dr=-tau.diff(eps).subs({eps:0,r:1})/2
def delta(expr):return s.simplify(expr.subs(r,1+eps*dr).diff(eps).subs(eps,0))
# Wald derivative dW23/dK01 = 1/3 and d(R/2)/dK01 = 1
ans=(delta(mh/2),delta(r**2+eps*8*b/(3*r**2)),delta(2*mh.diff(r,2)/tau.diff(r)**2))
print('dr; response',dr,ans)
dF=s.integrate(-L.diff(eps).subs({N:1,f:base}).doit(),(r,s.Symbol('z',positive=True),s.oo))
z=s.Symbol('z',positive=True)
dF=s.series(dF.subs(m,z+1/z).subs(z,1+t/2+5*t*t/8),t,0,3).removeO().expand()
print('dF',dF)
assert all(s.expand(x-y)==0 for x,y in zip(ans,(dF.coeff(t,0)/2,-2*dF.coeff(t),-4*dF.coeff(t,2))))
p=s.symbols('rho',real=True)
assert s.simplify((1+p*s.atan(p)).diff(p,2)-2/(1+p*p)**2)==0
print('null integral',s.integrate(1/(1+p*p)**2,(p,-s.oo,s.oo)))
lines=Path('evidence/exact.txt').read_text().split('floor(A+1/2)\n')[1].splitlines()
def sub(n,k):return Fr(k*(n*n-1),n+k)
for q in range(1,601):
 w=Fr(q%2,2);j=Fr(q,3)-round(Fr(q,3))
 Q=[[Fr(q,6)+m+c for m in (-w,w)] for c in (j,j,-2*j)]
 L=[-Fr(q,2)+m for m in (-w,w)]
 D=[Fr(q,3)-c for c in (j,j,-2*j)];U=[d-q for d in D]
 alln=sum(Q,[])+L+[q]+D+U
 assert all(n.denominator==1 for n in alln) and sum(alln)==0
 cp=lambda X:3*sum(v for v in X if v>0)
 d=cp(alln)
 weak=1 if w else sub(2,cp([e[0] for e in Q]+[L[0]]))
 k=cp(Q[0]+[D[0],U[0]])
 col=1+sub(2,k) if j else sub(3,k)
 ir=d-1-weak-col
 assert (ir/8+Fr(1,2)).denominator>1
 assert lines[q-1].split()==list(map(str,[q,d,cp(L+[q]),ir,int(ir/8+Fr(1,2))]))
print('all rows',len(lines))
for D in (54,540,2700):
 M=(D-1)//8; arr=[1]+[0]*M
 for j in range(1,M+1,2):
  old=arr.copy()
  for k in range(1,M//j+1):
   t=comb(4*D,k)
   for i in range(M-j*k+1):arr[i+j*k]+=old[i]*t
 print('count',D,log2(sum(arr))/D)
print('rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
