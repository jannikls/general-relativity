if not __debug__:
    raise SystemExit("Unoptimized Python required")
"""Exact rational Kerr tensor identity, coordinate jets and symbolic proof reductions."""
def matrices():
    import numpy as np
    # Basis of symmetric Lorentz-traceless fields, diagonal 33 dependent.
    h=[]
    for i in range(4):
        for j in range(i+1):
            if (i,j)==(3,3): continue
            A=np.zeros((4,4),dtype=np.int64)
            A[i,j]=A[j,i]=1
            A[3,3]=A[0,0]-A[1,1]-A[2,2]
            h.append(A)
    h=np.array(h)
    eta=np.diag([-1,1,1,1])
    gram=np.einsum('iab,jab->ij',h,h)
    def basis():
        y=np.zeros((5,5,9,9),dtype=np.int64)
        y[0,4]=gram
        yield y
        for k in (1,2):
            T=np.zeros((4,4),dtype=np.int64);T[0,k]=T[k,0]=1
            P=np.einsum('iab,jab->ij',h,T@h+h@T)
            T=np.zeros((4,4),dtype=np.int64);T[0,3]=T[3,0]=1
            S=np.einsum('iab,jab->ij',h,T@h+h@T)
            y=np.zeros_like(y)
            for j in range(5):y[j,j]=P
            yield y
            y=np.zeros_like(y)
            y[3,k]=-2*gram; y[3,0]=-2*P;y[k,0]=-2*S
            yield y
        pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
        for U in range(6):
            E,H=((1,0) if U<3 else (0,1));P=np.diag([-2,1,1])
            def boot(t,v):
                L=np.array([[t,0,0,v],[0,1,0,0],[0,0,1,0],[v,0,0,t]])
                W=np.array([[L[i,k]*L[j,l]-L[i,l]*L[j,k] for k,l in pairs] for i,j in pairs])
                W[2,2]=W[5,5]=1
                return W.T@np.block([[E*P,H*P],[H*P,-E*P]])@W
            T=[boot(1,0),boot(1,0)+boot(0,1)-2*boot(0,0),boot(1,1)-boot(1,0)-boot(0,1)+boot(0,0)][U%3]
            R=np.zeros((4,4,4,4),dtype=np.int64)
            for i,(r,s) in enumerate(pairs):
                for j,(k,l) in enumerate(pairs):
                    R[r,s,k,l]=R[s,r,l,k]=T[i,j];R[s,r,k,l]=R[r,s,l,k]=-T[i,j]
            y=np.zeros_like(y)
            y[0,4]=2*np.einsum('ikjl,aij,bkl->ab',R,h,eta@h@eta)
            for d in range(1,4):
                # commutator [D_d,D_0]h_ij=-R^k_i d0 h_kj-... 
                y[d,4]=2*np.einsum('ki,aij,bkj->ab',R[:,:,d,0],h,eta@h)
            yield y
    A=np.zeros((4,45),dtype=np.int64)
    for k in range(4):
        A[:,9*k:9*k+9]=eta[k,k]*h[:,k,:].T
    piv=[0,1,3,6]
    Q=np.delete(np.eye(45,dtype=np.int64),piv,axis=1)
    Q[piv]=A@Q
    if np.any(A@Q) or np.any(h[:,0,0]-np.trace(h[:,1:,1:],axis1=1,axis2=2)):
        raise ArithmeticError('constraints')
    out=[]
    def emit(k,N):
        T=Q.T@N@Q
        if np.any(T-T.T):
            raise ArithmeticError('symmetry')
        for i,j in zip(*np.nonzero(np.tril(T))):
            out.append('{%d,%d,%d,%d},'%(k,i,j,T[i,j]))
    emit(0,np.kron(np.eye(5,dtype=np.int64),gram))
    for k,v in enumerate(basis(),1):
        N=v.transpose(0,2,1,3).reshape(45,45)
        emit(k,N+N.T)
    return '\n'.join(out)+'\n'

import sys
from pathlib import Path
import sympy as sp
from itertools import product
from functools import cache
from flint import fmpq as Q, fmpq_mat as Matrix
__author__ = 'Jannik Schilling'
ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode=True
import covariant as ds
from boundary import flux, spectral

def check(ok,why):
    if not ok:
        raise ArithmeticError(why)
def zero(y,why):
    check(sp.cancel(sp.together(y))==0,why)

def scalar():
    x,h,e,g,q,a,b,m=sp.symbols('x h e g q a b m')
    y=sp.Function('y')(x)
    D=x*x-2*m*x+a*a
    T=g*x*x-q
    p,w=1+h*x,1-h*x
    d,c=p*p+e,w*w+e
    V=(p*(y.diff(x)+T*y/D)-h*y)/d
    W=(w*(-y.diff(x)+T*y/D)-h*y)/c
    lam=2+6*g/h-(1-3*e)*b/h**2
    k=2*(b-2*g*h)/h**2
    F=h*(g*(e+1)*(e-2)+q*h*h*(e+2)-h*(e+1)+a*a*h**3)-2*b*e*(e+1)
    A=(D*(W-V)).diff(x)+T*(W+V)-k*y
    N=(D*y.diff(x)).diff(x)-(T*T/D+b*x*x+lam)*y-2*h*D*(W+V)
    zero(A*d*c+2*(p*w+e)*N-4*F*y/h**2,'GSW proportionality')
    zero((d*c).diff(x)-2*h*(p*c-w*d),'integrating factor')
    zero(N-((D*y.diff(x)/(d*c)).diff(x)*d*c-(T*T/D+b*x*x+lam+
             2*h*(T*(p*c+w*d)-h*D*(c+d))/(d*c))*y),'self-adjoint form')
    # Both orientations of the desingularized chart by x -> -x, m -> -m.
    H,J,G,U,Z,Y=sp.symbols('H J G U Z Y')
    D=x*x-2*H*x+J
    T=G*(x*x+J)
    p,w=1+x,1-x
    d,c=p*p+e,w*w+e
    Yx=(d*Z+(D-T*p)*Y)/(p*D)
    B=(2*H*(1+e)+G*(e*e*x+2*e*e-e*J*x-e*x+4*e-2*J*x+2*J-2*x+2)-(1+e)*x+J*x-2*J)/(1+e)
    Zx=(U*(x-1)+B/c)*Y+(-2*w/c+T/D)*Z
    E=D*Yx
    n=E.diff(x)+E.diff(Y)*Yx+E.diff(Z)*Zx-(T*T/D+U*x*x+2+6*G-(1-3*e)*U)*Y-2*(Z+(-w*D*Yx+(w*T-D)*Y)/c)
    u=(G*(e+1)*(e-2)-J*G*(e+2)-(e+1)+J)/(2*(e+1)*e)
    zero(n.subs(U,u),'chart system')
    # Mixed tetrad numerator vanishes at p_A+p_B=0.
    P,X1,X2,X12=sp.symbols('P X1 X2 X12')
    zero((-P*X12-h*X1+P*X12-h*X2)-h/P*(-P*X2-P*X1),'mixed cancellation')
    # Angular equation, x=-i sqrt(J)(1-t).
    t,v,L=sp.symbols('t v L')
    xx=-sp.I*v*(1-t)
    z=t*(2-t)
    p,w=1+xx,1-xx
    d,c=p*p+e,w*w+e
    yy=sp.Function('S')(t)
    yx=yy.diff(t)/(sp.I*v)
    Vs=(p*(yx+G*yy)-yy)/d+(w*(-yx+G*yy)-yy)/c
    C=(1+xx**2+e)**2-4*xx**2
    raw=-(z*yy.diff(t)).diff(t)-(G**2*v*v*z+U*xx**2+L)*yy-2*v*v*z*Vs
    rhs=(-G**2*v*v*z+U*v*v*(1-t)**2-L)*C-4*v*v*z*(G*(1-xx**2+e)-(1+xx**2+e))
    zero(C*raw+C*(z*yy.diff(t)).diff(t)-rhs*yy-4*v*v*z*(1-t)*(e-1+xx**2)*yy.diff(t),'angular Riccati')
    f=ds.radial()
    ratio=f.subs({ds.a:a,ds.w:sp.I*g,ds.m:sp.I*(q+a*a*g)/a,
                  ds.L:-2/h+4*g/b,ds.v:-lam+a*a*g*g+2*g*q})
    zero(ratio+48*b*b*F/h**5,'DS to GSW spectral curve')
    ds.angular(f)
    print('Both scalar equations, spectral curve dictionary, removable mixed denominator and radial charts PASS',flush=True)

def tensor_identity():
    """Generic rational identity in the principal frame, using the variation of Ricci."""
    from flint import fmpq_mpoly_ctx
    import itertools
    ctx=fmpq_mpoly_ctx.get(('r','x','M','j','G','Q','e'))
    unit=ctx.constant(1)
    factors=[]
    class K:
        # Exact numerator, sparse list of named denominator factors with multiplicities.
        def __init__(self,n=0,d=()):
            self.n=n*unit
            self.d=tuple(d) if self.n else ()
        def __neg__(self):
            return K(-self.n,self.d)
        def __add__(self,b):
            if isinstance(b,int):b=K(b)
            if not self.n:return b
            if not b.n:return self
            u,v=self.n,b.n
            z=[]
            for i,(l,r) in enumerate(itertools.zip_longest(self.d,b.d,fillvalue=0)):
                if l<r:u=u*factors[i]**(r-l)
                if r<l:v=v*factors[i]**(l-r)
                z.append(max(l,r))
            return K(u+v,z)
        __radd__=__add__
        def __sub__(self,b):return self+(-b)
        def __rsub__(self,b):return b+(-self)
        def __mul__(self,b):
            if isinstance(b,int): return K(self.n*b,self.d)
            return K(self.n*b.n,[l+r for l,r in itertools.zip_longest(self.d,b.d,fillvalue=0)])
        __rmul__=__mul__
        def half(self):return K(self.n/2,self.d)
        def inv(self):
            check(not self.d,'polynomial denominator')
            factors.append(self.n)
            return K(1,[0]*(len(factors)-1)+[1])
        def diff(self,i):
            a=K(self.n.derivative(i),self.d)
            for k,n in enumerate(self.d):
                if n:
                    v=factors[k].derivative(i)
                    if v:
                        z=list(self.d)
                        z[k]+=1
                        a=a-K(self.n*v*n,z)
            return a
        def reduce(self):
            if not self.d:return self
            n=self.n
            z=list(self.d)
            for k in range(len(z)):
                while z[k]>0:
                    u,v=divmod(n,factors[k])
                    if v:break
                    n=u
                    z[k]-=1
            return K(n,z)
    r,x,M,j,G,Q,e=map(K,ctx.gens())
    s=r*r-x*x
    si=s.inv()
    B=((G*(e+1)*(e-2)+Q*(e+2)-(e+1)+j)*(e*(e+1)).inv()).half()
    lam=2+6*G-(1-3*e)*B
    D=[r*r-2*M*r+j,x*x+j]
    di=[A.inv() for A in D]
    Y=[r,x]
    t=[G*y*y-Q for y in Y]
    I=range(4)
    sgn=lambda i:1-2*(i%2)
    h=lambda i:i//2
    p=[1+sgn(i)*Y[h(i)] for i in I]
    w=[(a*a+e).inv() for a in p]
    # The unnormalized null frame has one off-diagonal pair per coordinate.
    metric=[-2*s*di[0],2*s*di[1]]
    gi=[(-D[0]*si).half(),(D[1]*si).half()]
    def g(a,b):return metric[h(a)] if (a^1)==b else K()
    # The mixed commutators vanish. [e+,e-] is twice the derivative
    # of the common Killing part, using xi^a=-g^{a,bar a}.
    def bracket(a,b,c):
        if (a^1)!=b:return K()
        i=h(a)
        return sgn(a)*di[i]*(-4*Y[i]*gi[h(c)]-(D[i].diff(i) if h(c)==i else K()))
    def partial(i,k):return sgn(i)*k.diff(h(i))
    @cache
    def conn(a,b,c):
        # Koszul formula for nabla_{e_a} e_b in direction e_c.
        z=c^1
        return ((partial(a,g(b,z))+partial(b,g(a,z))-partial(z,g(a,b))+
                 bracket(a,b,c)*metric[h(c)]-bracket(b,z,a^1)*metric[h(a)]
                 +bracket(z,a,b^1)*metric[h(b)])*gi[h(c)]).half().reduce()
    for a,b,c in product(I,repeat=3):
        check(not (conn(a,b,c)-conn(b,a,c)-bracket(a,b,c)).n,'torsion')
        check(not (partial(a,g(b,c))-conn(a,b,c^1)*metric[h(c)]-
                   conn(a,c,b^1)*metric[h(b)]).n,'metric compatibility')
    # Reduce both second derivatives in the Cauchy product basis.
    ode=[]
    for i in (0,1):
        a,b=2*i,2*i+1
        k=t[i]*di[i]
        m=(k*k+(B*Y[i]*Y[i]+lam)*di[i]+2*((p[a]*k-1)*w[a]+(p[b]*k-1)*w[b])).reduce()
        n=(-D[i].diff(i)*di[i]+2*(p[a]*w[a]-p[b]*w[b])).reduce()
        ode.append((m,n))
    def add(*vs):return [sum(a).reduce() for a in zip(*vs)]
    def mul(c,v):return [c*u for u in v]
    Z=[K(1),K(),K(),K()]
    def deriv(a,v):
        i=h(a)
        mask=1<<i
        m,n=ode[i]
        ans=[]
        for k in I:
            o=k|mask
            u=v[k].diff(i)
            u=u+(v[o]*n+v[k^mask] if k&mask else v[o]*m)
            ans.append((sgn(a)*u+t[i]*di[i]*v[k]).reduce())
        return ans
    def cov(f,a,*indices):
        rows=[deriv(a,f(*indices))]
        for k,b in enumerate(indices):
            for d in I:
                z=conn(a,b,d)
                if z.n:rows.append(mul(-z,f(*indices[:k],d,*indices[k+1:])))
        return add(*rows)
    def van(v,label):
        for i,k in enumerate(v):
            check(not k.n,(label,i,len(k.n)))
    @cache
    def V(a):
        return mul(w[a],add(mul(p[a],deriv(a,Z)),mul(-1,Z)))
    @cache
    def H(a,b):
        if b<a:return H(b,a)
        factor=K(1) if b==(a^1) else 2*(p[a]+p[b]).inv()
        return [v.reduce() for v in mul(factor,add(cov(V,a,b),cov(V,b,a)))]
    van(add(*(mul(gi[h(a)],H(a,a^1)) for a in I)),'generic trace')
    print('Generic trace PASS',flush=True)
    @cache
    def dH(a,b,c):
        return cov(H,a,b,c)
    for i in I:
        van(add(*(mul(gi[h(a)],dH(a,a^1,i)) for a in I)),('generic divergence',i))
        print('Generic divergence PASS',i,flush=True)
    @cache
    def delta(k,i,j):
        return add(dH(i,j,k),dH(j,i,k),mul(-1,dH(k,i,j)))
    for i,jj in itertools.combinations_with_replacement(I,2):
        # Twice the linearized vacuum Ricci tensor plus the massive term.
        z=[mul(B,H(i,jj))]
        for a in I:z.append(mul(gi[h(a)],cov(delta,a,a^1,i,jj)))
        van(add(*z),('generic tensor wave',i,jj))
        print('Generic FP PASS',i,jj,flush=True)


def raw(a,r0,x0,h,e,g,q):
    # Analytic Carter coordinate x=-iy. Exact local Taylor multiplication matrices.
    idx=range(4)
    pairs=list(product(idx,repeat=2))
    basis=[(j,k-j) for k in range(5) for j in range(k+1)]
    n=len(basis)
    def mat(f):
        return Matrix([[f(i,j,k,l) for k,l in basis] for i,j in basis])
    def sm(it):
        i=iter(it)
        return sum(i,next(i))
    I=mat(lambda i,j,k,l:int((i,j)==(k,l)))
    O=Matrix(n,n)
    r=r0*I+mat(lambda i,j,k,l:int((i-k,j-l)==(1,0)))
    x=x0*I+mat(lambda i,j,k,l:int((i-k,j-l)==(0,1)))
    dr=mat(lambda i,j,k,l:k if (k-i,l-j)==(1,0) else 0)
    dx=mat(lambda i,j,k,l:l if (k-i,l-j)==(0,1) else 0)
    B=[O,dr,dx,O]; op=[g*I,dr,dx,-q*I]
    b=(h*(g*(e+1)*(e-2)+q*h*h*(e+2)-h*(e+1)+a*a*h**3))/(2*e*(e+1))
    lam=2+6*g/h-(1-3*e)*b/h**2
    D=r*r-2*r+a*a*I
    E=x*x+a*a*I
    W=r*r-x*x
    J=W.inv()
    def array():
        return [[O]*4 for _ in idx]
    G=array()
    G[0][0]=(E-D)*J
    G[0][3]=G[3][0]=(D*x*x-E*r*r)*J
    G[3][3]=(E*r**4-D*x**4)*J
    G[1][1]=W*D.inv()
    G[2][2]=-W*E.inv()
    ig=array()
    inv=(D*E).inv()
    ig[0][0]=-G[3][3]*inv
    ig[3][3]=-G[0][0]*inv
    ig[0][3]=ig[3][0]=G[0][3]*inv
    ig[1][1]=D*J
    ig[2][2]=-E*J
    for i,j in pairs:
        check(sm(G[i][k]*ig[k][j] for k in idx)==(I if i==j else O),'Carter inverse')
    def dg(i,j,l):
        return B[i]*G[j][l]-G[j][l]*B[i]
    @cache
    def conn(i,j,k):
        return sm(ig[i][l]*(dg(j,k,l)+dg(k,j,l)-dg(l,j,k)) for l in idx)/2
    T=[];V=[];p=[];ode=[]
    for y,d,k in [(r,D,1),(x,E,2)]:
        for sign in [1,-1]:
            T.append([y*y*d.inv(),sign*I if k==1 else O,sign*I if k==2 else O,d.inv()])
            p.append(I+sign*h*y)
            V.append((p[-1]**2+e*I).inv()*(p[-1]*(sign*B[k]+(g*y*y-q*I)*d.inv())-h*I))
        ode.append(B[k]*d*B[k]-(g*y*y-q*I)**2*d.inv()-b*y*y-lam*I-2*h*d*(V[-1]+V[-2]))
    # Four columns span all separated Cauchy products.
    Z=Matrix(n,4)
    for i,(j,k) in enumerate(basis):
        if j<2 and k<2:
            Z[i,2*j+k]=1
        else:
            axis=int(j<2)
            line=basis.index((j-2,k) if axis==0 else (j,k-2))
            M=ode[axis]
            for a1 in idx:
                Z[i,a1]=-sum(M[line,u]*Z[u,a1] for u in range(i))/M[line,i]
    def van(y,nrows,why):
        check(all(not x for row in y.tolist()[:nrows] for x in row),why)
    for t in ode:
        van(t*Z,6,'separated recurrence')
    dual=[[(-D if i<2 else E)*J*sm(G[j][k]*T[i^1][k] for k in idx)/2 for j in idx] for i in idx]
    cov=[sm(dual[i][j]*V[i]*Z for i in idx) for j in idx]
    def grad(i,j):
        return op[i]*cov[j]-sm(conn(k,i,j)*cov[k] for k in idx)
    Y={(i,j):grad(i,j)+grad(j,i) for i,j in pairs}
    tab={(A,C):2*(p[A]+p[C]).inv()*sm(T[A][i]*T[C][j]*Y[i,j] for i,j in pairs) for A,C in pairs}
    H={(i,j):sm(dual[A][i]*dual[C][j]*tab[A,C] for A,C in pairs) for i,j in pairs}
    van(sm(ig[i][j]*H[i,j] for i,j in pairs),6,'raw trace')
    @cache
    def grad2(k,i,j):
        return op[k]*H[i,j]-sm(conn(l,k,i)*H[l,j]+conn(l,k,j)*H[i,l] for l in idx)
    for j in idx:
        van(sm(ig[i][k]*grad2(k,i,j) for i,k in pairs),3,'raw divergence')
    @cache
    def R(i,j,k,l):
        def deriv(v,u):
            return B[v]*u-u*B[v]
        return deriv(k,conn(i,j,l))-deriv(l,conn(i,j,k))+sm(conn(i,k,u)*conn(u,j,l)-conn(i,l,u)*conn(u,j,k) for u in idx)
    HH={(k,l):sm(ig[i][k]*ig[j][l]*H[i,j] for i,j in pairs) for k,l in pairs}
    for i,j in pairs:
        if j<i:continue
        wave=sm(ig[k][l]*(op[k]*grad2(l,i,j)-sm(conn(u,k,l)*grad2(u,i,j)+
                        conn(u,k,i)*grad2(l,u,j)+conn(u,k,j)*grad2(l,i,u) for u in idx)) for k,l in pairs)
        curvature=sm(G[i][u]*R(u,k,j,l)*HH[k,l] for k,l in pairs for u in idx)
        van(wave+2*curvature-b*H[i,j],1,'raw Fierz-Pauli')
    check(Matrix([H[i,j].tolist()[0] for i,j in pairs]).rank()==4,'raw rank')
    print('4D TT and 10 FP rows on four Cauchy columns PASS',a,r0,x0,h,e,g,q,flush=True)

def horizon():
    import sympy as s
    v,t,z,p,c,u=s.symbols('v t z p c u')
    r=t+2;f=t/r;q=(v,t,z,p);I=range(4)
    g=s.diag(-f,0,r*r/(1-z*z),r*r*(1-z*z));g[0,1]=g[1,0]=1
    h=s.Matrix(4,4,lambda i,j:sum(s.Function('h%d%d_%d'%(min(i,j),max(i,j),n))(z,p)*t**n for n in range(3)))
    inv=g.inv()
    from functools import cache
    def D(i,x):return x.diff(q[i])
    @cache
    def G(i,j,k):return s.cancel(sum(inv[i,l]*(D(j,g[l,k])+D(k,g[l,j])-D(l,g[j,k]))/2 for l in I))
    @cache
    def R(i,j,k,l):return s.cancel(D(k,G(i,j,l))-D(l,G(i,k,j))+sum(G(i,k,m)*G(m,l,j)-G(i,l,m)*G(m,k,j) for m in I))
    def E(i,x):return D(i,x) if i else c*x
    @cache
    def U(k,i,j):return E(k,h[i,j])-sum(G(m,k,i)*h[m,j]+G(m,k,j)*h[i,m] for m in I)
    def wave(i,j):
        H=inv*h*inv
        return -u*h[i,j]+sum(inv[k,l]*(E(k,U(l,i,j))-sum(G(m,k,l)*U(m,i,j)+G(m,k,i)*U(l,m,j)+G(m,k,j)*U(l,i,m) for m in I)) for k in I for l in I)+2*sum(g[i,m]*R(m,k,j,l)*H[k,l] for m in I for k in I for l in I)

    def base(x):
        return x.subs({t:0,z:0})
    A=h[0,0]
    B=h[0,1]
    C=h[0,2]
    lap=lambda x:x.diff(z,2)+x.diff(p,2)
    zero(base(wave(0,0)-(2*c-s.Rational(1,2))*A.diff(t)-(c-u-s.Rational(1,2))*A-
              (c-s.Rational(1,4))*B-lap(A)/4),'ingoing vv equation')
    zero(base((wave(0,2)+u*C-A.diff(z)-lap(C)/4).subs(c,0)),'ingoing vA equation')
    div=sum(inv[i,j]*U(i,j,0) for i in I for j in I)
    zero(base((div-A.diff(t)-A-B/2-(C.diff(z)+h[0,3].diff(p))/4).subs(c,0)),'ingoing divergence')
    print('Schwarzschild horizon obstruction, static vector equation and divergence PASS',flush=True)

def static(l1):
    s=sp

    a,b,c,d,e=s.symbols('a b c d e')
    x,z=s.symbols('x z')
    f=x/(1+x)
    L=2 if l1 else z+6
    D=f*L*d*d
    E=0 if l1 else 2*L*(L-2)*e*e
    q=a*a+b*b+2*c*c
    X=L*q+2*(L-1)*D+(L-4)*E+f*(4*(b-c)**2+10*D+2*E)-8*L*f*(b-c)*d+8*L*f*(L-2)*e*d
    X+=(1-f)**2/(2*f)*((a-b)**2+D)-(1-f)*(4*(a-c)*(b-c)+2*D-2*E)
    X+= (2-4*f)*(q+2*D)+2*D*(2*(1-f)-(1-f)**2/(4*f)) if l1 else (1-f)*(q+2*D+E)
    m=(s.hessian(X,[a,b,c,d] if l1 else [a,b,c,d,e])/2).applyfunc(s.factor)

    if l1:
        check(s.simplify(m*s.Matrix([1,1,-1,1]))==s.zeros(4,1),'translation')
    for j in range(1,4 if l1 else 6):
        N,T=s.factor(m[:j,:j].det(method='domain-ge')).as_numer_denom()
        for u in (N,T):
            check(min(s.Poly(u,x,z).coeffs())>0,'static principal minor')
    print('Static angular form PASS', 'dipole with exact kernel' if l1 else 'all L >= 6 by coefficient positivity')

def current_matrices():
    """Polarize the current in a parallel frame, retaining both ordered shear entries."""
    import numpy as np
    # Independently impose the constraints on the 41 unit Cauchy vectors.
    fields=np.zeros((5,41,4,4),dtype=np.int64)
    n=0
    for b in range(5):
        for i in range(4):
            for j in range(i+1):
                if (b==0 and j==0) or (i==j==3):
                    continue
                fields[b,n,i,j]=fields[b,n,j,i]=1
                n+=1
        if b:
            fields[b,:,3,3]=fields[b,:,0,0]-fields[b,:,1,1]-fields[b,:,2,2]
    fields[0,:,0,:]=fields[0,:,:,0]=sum(fields[i,:,i,:] for i in range(1,4))
    fields[0,:,3,3]=fields[0,:,0,0]-fields[0,:,1,1]-fields[0,:,2,2]
    check(n==41,'basis count')
    M=np.zeros((12,41,41),dtype=np.int64)
    for line in (ROOT/'energy.inc').read_text().splitlines():
        k,i,j,n=map(int,line.strip('{},').split(','))
        M[k,i,j]=M[k,j,i]=n
    pair=lambda x,y:x.reshape(41,16)@y.reshape(41,16).T
    X=fields
    sig=[-1,1,1,1]
    check(np.array_equal(sum(pair(x,x) for x in X),M[0]),'energy norm')
    A=pair(X[0],X[4])
    check(np.array_equal(A+A.T,M[1]),'energy shift')
    for axis in (1,2):
        for shear in (0,1):
            # Matrix of alpha*dN, then the differentiated positive pairing.
            dN=np.zeros((4,4),dtype=np.int64)
            if shear:
                dN[axis,3]=dN[3,axis]=1
            else:
                dN[0,axis]=1
            def half(i,Y):
                D=np.zeros_like(dN)
                D[0,:]=D[:,0]=dN[i,:]
                return D@Y+Y@D
            A=pair(X[4],half(0,X[4]))
            for i in range(4):
                A+=sig[i]*(pair(X[i],half(0,X[i]))-2*pair(X[i],half(i,X[0])))
                A-=dN[0,i]*pair(X[i],X[0])
                for j in range(4):
                    A-=sig[i]*dN[i,j]*pair(X[i],X[j])
            check(np.array_equal(A+A.T,M[2*axis+shear]),'full deformation contraction')
    # Direct rank-four transformation, sampled at three independent rapidities.
    # After pair antisymmetry the only possible factors are 1, v^2 and v*cosh.
    pairs=((0,1),(0,2),(0,3),(2,3),(3,1),(1,2))
    eta=np.diag(sig)
    for odd in (0,1):
        R=np.zeros((4,4,4,4),dtype=np.int64)
        for k,(i,j) in enumerate(pairs):
            a,b=pairs[(k+3*odd)%6]
            c=(-2,1,1)[k%3]*(-1 if k>=3 and not odd else 1)
            R[i,j,a,b]=R[j,i,b,a]=c
            R[i,j,b,a]=R[j,i,a,b]=-c
        for v,h in ((0,4),(3,5),(-3,5)):
            L=np.diag([h,4,4,h])
            L[0,3]=L[3,0]=v
            S=np.einsum('ia,jb,kc,ld,ijkl->abcd',L,L,L,L,R,optimize=True)
            A=2*pair(X[0],np.einsum('abcd,nbd->nac',S,eta@X[4]@eta))
            for i in range(1,4):
                F=eta@S[:,:,i,0]
                A+=pair(X[i],F.T@X[4]+X[4]@F)
            a,b,c=M[6+3*odd:9+3*odd]
            check(np.array_equal(A+A.T,16*(16*a+v*v*b+v*h*c)),'rank four curvature contraction')
    # Check the four signed geometric coefficients from the metric. Work with
    # sin(theta) removed from the theta derivative and the azimuthal leg.
    u,k,x=sp.symbols('u k x',positive=True)
    S=1+k*k*x*x
    z=1-2*u+k*k
    A=(1+k*k)**2-k*k*z*(1-x*x)
    lapse=z*S/A
    omega=2*k*u*u/A
    dr=lambda f:-u*(u*f.diff(u)+k*f.diff(k))
    # Divide all four entries by u^2/(S A^(3/2)), cancelling square roots.
    zero(A**2*dr(lapse)/(2*u**2)-((1+k*k)**2*(1-k*k*x*x)-4*u*k*k*(1-x*x)),'radial acceleration')
    zero(-A**2*lapse.diff(x)/(2*u)+2*z*k*k*x*(1+k*k),'polar acceleration')
    zero(A**2*dr(omega)/(2*u**3)+k*(3+k*k+k*k*x*x*(1-k*k)),'radial shear')
    zero(-A**2*omega.diff(x)/(2*u**2)-2*k**3*x*z,'polar shear')
    print('Polarized 41 by 41 matrices PASS full deformation, curvature and signed lapse and shear')


def angular_pole_bounds():
    """Exclude real radial poles using both angular expectations, in the detuning cone."""
    q=sp.Rational
    y=sp.Symbol('y')
    # The five weighted ladder coefficients in the Hermitian perturbation of K_1.
    H=sp.zeros(5)
    for i,c in enumerate((1,sp.sqrt(6)/2,sp.sqrt(6)/2,1)):
        H[i,i+1]=H[i+1,i]=c
    zero(H.charpoly(y).as_expr()-y*(y*y-4)*(y*y-1),'first angular loss')
    g=q('.588')
    check(4*g+18*g*g<10 and 4*g+g*g<3,'angular frequency losses')
    check(20*sp.sqrt(2)*g<17,'radial frequency loss')
    # For |D| normalized by |h*r|^2, suffice to beat c*sqrt((1+u)^2+v^2).
    c=q(2,5)
    m=q('7.5')
    u=q('.1')
    check(g/m+2*g/m**2<=u,'large mass real inverse parameter')
    check(1-2*u-(4*m+5+6*g*u)/(3*m*m)>=q('.59'),'large mass real constant')
    check(2*g/m**2<=q('.021') and 2-q(8,3)*u-2*g/m**2>=q('1.71'),'large mass linear terms')
    check((10+6*g*u)/(3*m*m)<=q('.062'),'large mass imaginary constant')
    real=lambda v:q('.59')-q('.021')*v-q(4,3)*v*v
    imag=lambda v:q('1.71')*v-q('.062')
    goal=lambda v:c*sp.sqrt((1+u)**2+v*v)
    a,b=q('.25'),q('.32')
    check(real(a)>goal(a) and imag(b)>goal(b) and q('1.71')>c,'outer v ranges')
    check(real(b)>0 and imag(a)>0 and real(b)**2+imag(a)**2>goal(b)**2,'middle v range')
    check(m*m-4*m-3-17>0 and 2*m*m>17+46,'large mass exclusion')
    # For mu >= 3, x=1/(mu*r), compare at v=.30+3x.
    x=sp.Symbol('x')
    u=q('.98')*x
    check(g+2*g/3<=q('.98'),'large angular real inverse parameter')
    v=q('.3')+3*x
    bound=q('.42')+q('.972')*x
    real=1-2*u-4*x/3+(126-9)*x*x/3-q('.392')*x*v-q(4,3)*v*v
    imag=(2-q('3.01')*x)*v-q('4.5')*x**2
    check(2*g/3==q('.392') and q(8,3)*q('.98')+2*g/3<=q('3.01'),'large angular linear terms')
    check(5+6*g*q('.98')<9 and (10+6*g*q('.98'))/3<q('4.5'),'large angular constant losses')
    for t in (0,q(1,3)):
        check((bound**2-c**2*((1+u)**2+v*v)).subs(x,t)>0,'convex norm chord')
        check((imag-bound).subs(x,t)>0,'concave imaginary part')
    check(imag.diff(x,2)<0 and 2-q('3.01')/3>c,'imaginary monotonicity')
    chk=sp.Poly(real-bound,x)
    check(chk.LC()>0 and chk.discriminant()<0,'real quadratic')
    check(126-3-46-12-q(17*17,4*9)>0,'large angular exclusion')
    print('Both angular expectations PASS radial pole separation, mass >= 7.5 or mass >= 3 with high angular expectation')


def multipliers():
    t,r,P,L=sp.symbols('t r P L',positive=True)
    f=1-2/r
    for p,want in [(1,1-f),(2,2-4*f)]:
        u=r**(-p)
        zero(-(r*r*f*u.diff(r)).diff(r)/u-want,'radial square')
    u=sp.sqrt(f)/r**2
    zero(-(r*r*f*u.diff(r)).diff(r)/u-(2-4*f+2*(1-f)-(1-f)**2/(4*f)),'dipole mixed square')
    # Normalized traceless Hessian coupling and sphere rough Laplacians.
    y,d=sp.symbols('y d',real=True)
    M=sp.zeros(5)
    for i,k in enumerate([2,sp.sqrt(6),sp.sqrt(6),2]):
        M[i,i+1]=M[i+1,i]=k
    zero(M.charpoly(y).as_expr().subs(M.charpoly(y).gen,y)-y*(y*y-16)*(y*y-4),'angular coupling')
    # Agmon test after V=exp(phi)F. b_R and b_I multiply F'.
    x,z,w,h,bR,bI=sp.symbols('x z w h bR bI',real=True)
    before=x*x+z*z-h*h*w*w+bR*w*(x-h*w)-bI*w*z
    after=(x+bR*w/2)**2+(z-bI*w/2)**2-((bR/2+h)**2+(bI/2)**2)*w*w
    zero(before-after,'Agmon identity')
    check((1-sp.Rational(1,6))**2-sp.Rational(1,12)>(1+sp.Rational(1,6))/2,'pole separation')
    check(16*sp.sqrt(2)*sp.Rational(588,1000)<14,'frequency loss')
    check(10**2-4*10-3-14-8-25>0,'separated sector')
    # Half-detuning cone. Spend the positive frequency square against
    # the term linear in |K| and retain the whole angular Rayleigh sum.
    A,B=sp.symbols('A B',positive=True)
    zero(3*A*A/4-4*sp.sqrt(5)*A*B+sp.Rational(80,3)*B*B-
         3*(A-sp.Rational(8,3)*sp.sqrt(5)*B)**2/4,'radial frequency absorption')
    check(70-4-2-sp.Rational(80,3)-33>0,'large angular expectation')
    # The exact Schwarzschild GL angular factors vanish, and d_+ changes sign.
    mu=sp.Rational('0.17685086686363202127169639825067460329')
    gamma=sp.Rational('0.04615355306804532434123758098388256692')
    h=mu**2/(2*gamma)
    e=(mu**2-2*h*h-6*gamma*h)/(3*mu**2)
    for x,sign in [(2,-1),(3,1),(8,1),(9,-1)]:
        check(sign*((1+h*x)**2+e)*((1-h*x)**2+e)<0,'indefinite multiplier')
    # Minimum over constant positive mass shifts for a fixed witness.
    A,B,D=sp.symbols('A B D',positive=True)
    zero(A*D+B/D-2*sp.sqrt(A*B)-(sp.sqrt(A)*D-sp.sqrt(B))**2/D,'shift floor')
    check(matrices().encode()==(ROOT/'energy.inc').read_bytes(),'signed current matrices')
    print('Agmon completion, angular eigenvalue loss, radial shifts and 41 dimensional TT current PASS')

def main():
    if sys.flags.optimize:
        raise RuntimeError('optimized Python disabled')
    tensor_identity()
    scalar()
    for i in range(4):
        a=Q([2,4,9,1][i],[3,5,10,1][i])
        g=Q(1,20+i)
        raw(a,Q(3+i),Q(1,7+i),Q(2,5+i),Q(-3-i),g,Q(1,6) if i%2==0 else -g*a*a)
    horizon()
    static(True)
    static(False)
    angular_pole_bounds()
    current_matrices()
    multipliers()
    ds.geometry()
    ds.kerr_curvature()
    ds.current()
    ds.lapse()
    flux()
    ds.monopole()
    spectral()
    print('All exact checks PASS')

if __name__=='__main__':
    main()
