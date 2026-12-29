"""Exact quadratic source and local metric equations. No global metric reconstruction."""
from pathlib import Path
import sys,platform
sys.dont_write_bytecode=True
from itertools import product
from functools import cache
base=Path(__file__).resolve().parent/'base'
sys.path.insert(0,str(base))
import sympy as sp
import qqnm_covariant as c
from reduce_source import reduce_all,prove
from identities import frame_tests,radial
from qqnm_covariant import d,conn,up,inv,I

def symmetric(name,*indices):
    return sp.Symbol(name+''.join(map(str,indices)))
def general():
    """Pointwise test in a parallel orthonormal frame. Connection jets need
    only the lower-index symmetry. Derive inverse and Ricci by coefficient extraction.
    """
    t=sp.Symbol('t')
    g=sp.diag(-1,1,1,1)
    h,k=[sp.Matrix(4,4,lambda i,j:symmetric(name,*sorted((i,j)))) for name in ('h','k')]
    ig=g-t*g*h*g+t**2*(g*h*g*h*g-g*k*g)
    if any(sp.expand(v).coeff(t,j) for v in (g+t*h+t**2*k)*ig-sp.eye(4) for j in range(3)):
        raise ArithmeticError('inverse')
    def F(name,a,i,j,*l):return symmetric(name,a,*sorted((i,j)),*l)
    @cache
    def A(a,i,j):return F('C',a,i,j)
    def T(a,i,j,b):return F('U',a,i,j,b)
    def V(a,i,j,b):return F('V',a,i,j,b)
    def dh(i,j,b):return symmetric('H',*sorted((i,j)),b)
    @cache
    def grad(a,i,j,b):
        # d[(g+t h+...)^{-1}g (t C+t^2 L)] through degree two
        return t*T(a,i,j,b)+t*t*(V(a,i,j,b)-g[a,a]*sum(
           h[a,p]*T(p,i,j,b)+dh(a,p,b)*A(p,i,j) for p in I))
    def linear(T,i,j):return sum(T(a,j,i,a)-T(a,a,i,j) for a in I)
    def quadratic(i,j):
        return sum(A(a,a,p)*A(p,j,i)-A(a,j,p)*A(p,a,i)
                  -g[a,a]*(h[a,p]*(T(p,j,i,a)-T(p,a,i,j))
                  +dh(a,p,a)*A(p,j,i)-dh(a,p,j)*A(p,a,i)) for a,p in product(I,repeat=2))
    def raw(i,j):
        return sum(grad(a,j,i,a)-grad(a,a,i,j) for a in I)+t*t*sum(
          A(a,a,b)*A(b,j,i)-A(a,j,b)*A(b,a,i) for a,b in product(I,repeat=2))
    R=sp.Matrix(4,4,lambda i,j:sp.expand(raw(i,j)))
    R1=R.applyfunc(lambda p:p.coeff(t))
    R2=R.applyfunc(lambda p:p.coeff(t,2))
    def trace(x,y):return sum(x[i,j]*y[j,i] for i,j in product(I,repeat=2))
    for i in I:
        for j in range(i,4):
            if sp.expand(R1[i,j]-linear(T,i,j)) or sp.expand(R2[i,j]-linear(V,i,j)-quadratic(i,j)):
                raise ArithmeticError('Ricci',i,j)
            # Einstein traces, collecting the linear and quadratic coefficients.
            if i==j:
                gtr=trace(g,R1)
                tr2=trace(g,R2)-trace(g*h*g,R1)
                # Independent extraction of the scalar curvature coefficients.
                residual=sp.expand(trace(g,R)-t*trace(g*h*g,R1*t)-t*gtr-t*t*tr2)
                if residual:raise ArithmeticError('trace')
            for n in (1,2):
                direct=R[i,j]-(g[i,j]+t*h[i,j])*(t*gtr+t*t*tr2)/2
                expect=R1[i,j]-g[i,j]*gtr/2 if n==1 else R2[i,j]-(g[i,j]*tr2+h[i,j]*gtr)/2
                if sp.expand(direct).coeff(t,n).expand()!=expect.expand():
                    raise ArithmeticError('Einstein',i,j,n)
    print('SymPy exact inverse, Ricci and Einstein coefficient identities 10/10 at both orders',flush=True)
def all_sources(h,linear=False):
    # Ric(g+h)-Ric(g) from the exact difference of connections
    @cache
    def nab(i,j,k):
        return d(i,h[j][k],1)-sum(conn(i,j,p)*h[p][k]+conn(i,k,p)*h[j][p] for p in I)
    @cache
    def C(a,i,j):
        if i>j: return C(a,j,i)
        b=a^1
        return up[a]*inv(2)*(nab(i,j,b)+nab(j,i,b)-nab(b,i,j))
    @cache
    def Q(a,i,j):
        return -up[a]*sum(h[a^1][p]*C(p,i,j) for p in I)
    def grad(F,k,a,i,j,n):
        return d(k,F(a,i,j),n)+sum(conn(k,p,a)*F(p,i,j)-conn(k,i,p)*F(a,p,j)
                                     -conn(k,j,p)*F(a,i,p) for p in I)
    def ric(i,j):
        F,n=(C,1) if linear else (Q,2)
        v=sum(grad(F,a,a,j,i,n)-grad(F,j,a,a,i,n) for a in I)
        if linear: return v
        return v+sum(C(a,a,b)*C(b,j,i)-C(a,j,b)*C(b,a,i) for a,b in product(I,repeat=2))
    if linear: return [ric(i,j) for i in I for j in range(i,4)]
    return [ric(i,j) for i in I for j in range(i,4)]

def balance(mirror):
    # On a vacuum background with Ric'[h]=0 the vacuum Bianchi identity
    # requires divergence-free trace reversal of the raw quadratic Ricci.
    src=iter(all_sources(c.metric(mirror)))
    F=[[0]*4 for _ in I]
    for a in I:
        for b in range(a,4):F[a][b]=F[b][a]=next(src)
    tr=sum(up[j]*F[j][j^1] for j in I)
    def div(j,k):
        a=j^1
        return up[j]*(d(a,F[j][k],2)-sum(conn(a,j,b)*F[b][k]+conn(a,k,b)*F[j][b] for b in I))
    checks=[sum(div(j,k) for j in I)-d(k,tr,2)*inv(2) for k in I]
    for j,(num,den) in enumerate(reduce_all(checks)):
        if num:raise ArithmeticError('Bianchi',j,len(num),den)
    print('quadratic Einstein divergence 4/4 exact, mirror',mirror,flush=True)

def local_metric():
    """Analytic Gaussian normal recursion for k. 0 = spacelike normal, 2 = theta.
    Keep the complete jets of order below two and the quadratic Einstein tensor
    in arbitrary remainders. Do not prescribe global radiation data here.
    """
    p,q,r,s=sp.symbols('p q r s')
    G=sp.Matrix([[-1,0,0,0],[0,p,0,q],[0,0,s,0],[0,q,0,r]])
    g=G.inv()
    tang=range(1,4)
    pairs=[(i,j) for i in tang for j in range(i,4)]
    def jet(i,j,a,b):
        if not i*j:return sp.S.Zero
        return symmetric('k',*sorted((i,j)),*sorted((a,b)))
    # Ricci principal part from the connection difference with only k.
    def connection(a,i,j,b):
        return sum(G[a,d]*(jet(j,d,i,b)+jet(i,d,j,b)-jet(i,j,d,b))/2 for d in I)
    ric=sp.Matrix(4,4,lambda i,j:sp.expand(sum(
        connection(a,i,j,a)-connection(a,i,a,j) for a in I)))
    tr=sp.expand((G*ric).trace())
    Ein=ric-g*tr/2+sp.Matrix(4,4,lambda i,j:symmetric('L',*sorted((i,j))))
    if ric!=ric.T:raise ArithmeticError('symmetry')
    def eliminate(rows,variables):
        M,v=sp.linear_eq_to_matrix(rows,variables)
        sol=M.inv()*v
        sub=dict(zip(variables,sol))
        if any(sp.cancel(t.xreplace(sub))!=0 for t in rows):
            raise ArithmeticError('principal elimination')
        return sp.factor(M.det())
    z2=[jet(i,j,0,0) for i,j in pairs]
    con=list(Ein[0,:])
    if any(t.has(*z2) for t in con):raise ArithmeticError('constraint order')
    data=[jet(1,1,2,2),jet(1,2,0,2),jet(1,1,0,2),jet(2,3,0,2)]
    if any(con[0].has(jet(i,j,0,a)) or
           any(t.has(jet(i,j,a,2)) for t in con[1:])
           for i,j in pairs for a in tang): raise ArithmeticError('slice order')
    dc=eliminate(con,data)
    if sp.cancel(dc**2-p**4*s**6/256):raise ArithmeticError('slice determinant',dc)
    de=eliminate([Ein[i,j] for i,j in pairs],z2)
    if de!=-sp.Rational(1,32):raise ArithmeticError('evolution determinant',de)
    # Divergence of the residual once the six tangential rows vanish.
    def residual(i,j,d):
        return 0 if i*j else symmetric('C',i+j,d)
    normal=[residual(0,j,0) for j in I]
    div=[sum(G[i,d]*residual(i,j,d) for i,d in product(I,repeat=2)) for j in I]
    if sp.Matrix(div).jacobian(normal)!=-sp.eye(4):raise ArithmeticError('propagation')
    print('local metric 10/10 exact, constraint determinant',dc,'evolution',de,'Bianchi normal -I',flush=True)

def check():
    if not __debug__: raise RuntimeError('Assertions required')
    general()
    frame_tests()
    radial()
    prove()
    for mirror in (False,True):
        h=c.metric(mirror)
        allF=all_sources(h)
        pieces=[allF[k] for k in (4,6,9)]
        if any(f is not g for f,g in zip(pieces,c.raw(h))):raise ArithmeticError('projection')
        print('raw quadratic Ricci all components',len(allF),'program length',len(c.program(allF)[0]),flush=True)
        for k,r in enumerate(reduce_all(allF)):
            if not r[0] and mirror:raise ArithmeticError(('unexpected zero',k))
        print('reduced all ten quadratic components, mirror',mirror,flush=True)
    if reduce_all([c.source(True)],{'S':0,'St':0})[0][0]:raise ArithmeticError('mirror square')
    print('pure mirror curvature source vanishes identically',flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    if sys.argv[1:]==['local']:local_metric()
    elif len(sys.argv)>1: balance(bool(int(sys.argv[1])))
    else:check()
