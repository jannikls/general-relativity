"""Evaluate curvature at the sheet using exact metric two-jets; no field equations assumed."""
if not __debug__:
    raise RuntimeError("Enable assertions (no -O, -OO or PYTHONOPTIMIZE)")
import sympy as s
i4=range(4)
z,l,x,p=s.symbols('z l x p')
coords=[z,l,x,p]
def fn(n): return s.Function(n)(l,x)
R,h,w,o,C,D,E=map(fn,'Rhwocde')
a,b,c,d,e,f=s.symbols('a b c d e f')
q=s.diag(R**2/h,R**2*h)
G=s.zeros(4)
G[0,1]=G[1,0]=-1
G[2:,2:]=q
J=s.Matrix([[0,0,0,0],[0,0,2*w,2*o],[0,2*w,2*C,2*D],[0,2*o,2*D,2*E]])
H=s.Matrix([[0,0,0,0],[0,a,b,c],[0,b,d,e],[0,c,e,f]])
def check(label,expr):
    res=s.cancel(expr)
    assert res==0,(label,s.factor(res))
    print('PASS',label,flush=True)
def tensor(g,first,second):
    inv=g.inv().applyfunc(s.cancel)
    def lc(i,j,k):return (first[k][i,j]+first[j][i,k]-first[i][j,k])/2
    def dlc(i,j,k,n):return (second[n][k][i,j]+second[n][j][i,k]-second[n][i][j,k])/2
    Gam=[s.Matrix(4,4,lambda j,k:sum(inv[i,t]*lc(t,j,k) for t in i4)) for i in i4]
    def dg(i,j,k,n):return sum(inv[i,t]*(dlc(t,j,k,n)-sum(first[n][t,v]*Gam[v][j,k] for v in i4)) for t in i4)
    def ric(j,k):return s.cancel(sum(dg(i,k,j,i)-dg(i,i,j,k)+sum(Gam[i][i,t]*Gam[t][k,j]-Gam[i][k,t]*Gam[t][i,j] for t in i4) for i in i4))
    Ric=s.Matrix(4,4,ric)
    return (Ric-g*(inv*Ric).trace()/2).applyfunc(s.cancel),Gam,inv
one=[J]+[G.diff(t) for t in coords[1:]]
two=[[H if i==j==0 else one[min(i,j)].diff(coords[max(i,j)]) for i in i4] for j in i4]
T,conn,iv=tensor(G,one,two)
theta=2*R.diff(l)/R; shear=h.diff(l)/(2*h)
check('Gkk',T[1,1]+2*R.diff(l,2)/R+2*shear**2)
check('Gkphi',T[1,3]-o.diff(l)-theta*o)
div=-((R**2*shear).diff(x))/R**2-h.diff(x)*shear/h
check('Gkx',T[1,2]-w.diff(l)-theta*w-div+theta.diff(x)/2)
# Cross focusing at R independent of x.
project={i:0 for i in T[0,1].atoms(s.Derivative) if i.expr==R and x in i.variables}
expected=((h*C+E/h).diff(l)-h.diff(x,2)/2-h*w*w-o*o/h-(h*w).diff(x))/R**2
check('Gkn',T[0,1].subs(project)-expected)
check('Gnn second jet',T[0,0].diff(d)+h/(2*R**2))
check('Gnn second jet 2',T[0,0].diff(f)+1/(2*h*R**2))
for i,var in [(2,b),(3,c)]:check('GnA second jet '+str(i),T[0,i].diff(var)+s.Rational(1,2))
for i in [2,3]:
    for j in [2,3]:
        check('GAB trace switch',T[i,j].diff(a)+G[i,j]/2)
Txx=T[2,2]-G[2,2]*(T[2,2]*iv[2,2]+T[3,3]*iv[3,3])/2
check('TF transport diagonal',Txx.diff(C.diff(l))-1)
check('TF transport mixed',T[2,3].diff(D.diff(l))-2)
for i,j,allowed in [(0,0,{d,f}),(0,2,{b}),(0,3,{c}),(2,2,{a}),(2,3,set()),(3,3,{a})]:
    assert T[i,j].free_symbols.intersection({a,b,c,d,e,f})==allowed
print('PASS transverse freedom')
# Extremal horizon in ingoing Kerr. Project covariant derivatives through first kind coefficients.
r=s.symbols('r'); u=x*x; A=1-u; S=r*r+u
g=s.Matrix([[-1+2*r/S,1,0,-2*r*A/S],[1,0,0,-A],[0,0,S/A,0],[-2*r*A/S,-A,0,A*(r*r+1+2*r*A/S)]])
g0=g.subs(r,1); iv=g0.inv().applyfunc(s.cancel)
k=s.Matrix([1,0,0,s.Rational(1,2)])
# n_v=-1, n_phi=n_x=0, solve n^2=0 since g^rr=0
n=iv*s.Matrix([-1,iv[0,0]/(2*iv[0,1]),0,0])
check('n^2',n.dot(g0*n));check('k.n',k.dot(g0*n)+1); check('k^2',k.dot(g0*k))
dg=[g.diff(i).subs(r,1) for i in (z,r,x,p)]
def con(i,j):return s.cancel(-sum(n[t]*(dg[i][t,j]+dg[j][t,i]-dg[t][i,j])/2 for t in i4))
for i in i4:check('affine Killing horizon '+str(i),sum(k[j]*k[t]*(dg[j][i,t]+dg[t][i,j]-dg[i][t,j]) for t in i4 for j in i4))
check('omega x',sum(k[j]*con(2,j) for j in i4)-x/(1+u))
check('omega phi',sum(k[j]*con(3,j) for j in i4)+2*A/(1+u)**2)
check('theta transverse',2*(con(2,2)/g0[2,2]+con(3,3)/g0[3,3])+4/(1+u))
check('angular primitive',(x/(1+u)).diff(x)-A/(1+u)**2)
print('PASS ingoing Kerr, flip phi for positive J')
