"""Coordinate-basis electrovac calculation; work at u=i*tau, divide A by q.
Every equality is a rational-function identity, with continuation at the axes.
"""
from itertools import combinations,product
import sympy as sy

def geometry():
    x,y,a,u,phi,n=sy.symbols('x y a u phi n')
    z=a**2
    g0=1+z*x*x
    v=1+z
    p=1-x*x
    f=y*y-1
    w=2*a*(y-1)/v
    xx=[u,y,x,phi]
    ix=range(4)
    pairs=list(combinations(ix,2))
    def reduce(x):return sy.factor(x)
    def mat(i,j,fn):return sy.Matrix(i,j,lambda a,b:reduce(fn(a,b)))
    def check(t):
        for val in (t if isinstance(t,sy.MatrixBase) else [t]):
            if val!=0:assert sy.cancel(val)==0,val
    def simp(M):return M.applyfunc(reduce)
    twist=sy.Matrix([w,0,0,1])
    g=simp(sy.diag(-f*g0,g0/f,g0/p,0)+twist*twist.T*(p*v*v/g0))
    check(g.det()+(v*g0)**2)
    inv=simp(g.inv(method='DM'))
    A=sy.Matrix([(y-1)*(1-z*x*x)/g0,0,0,a*p/g0])
    jac=A.jacobian(xx)
    F=simp(jac.T-jac)
    up=simp(inv*F*inv)
    check(sy.Matrix([sum(sy.diff(g0*up[i,j],xx[i]) for i in ix) for j in ix]))
    for i,j,k in combinations(ix,3):
        check(F[j,k].diff(xx[i])+F[k,i].diff(xx[j])+F[i,j].diff(xx[k]))
    F2=reduce((1-z)*sum(F[i,j]*up[i,j] for i,j in product(ix,repeat=2)))
    check(F2+2*(1-z)*(1-6*z*x*x+z*z*x**4)/g0**4)
    low=[mat(4,4,lambda i,j:(g[i,j].diff(xx[k])+g[i,k].diff(xx[j])-g[k,j].diff(xx[i]))/2) for k in ix]
    C=[simp(inv*b) for b in low]
    def Rdown(i,j,k,l):
        expr=low[l][i,j].diff(xx[k])-low[k][i,j].diff(xx[l])
        return expr-low[k][:,i].dot(C[l][:,j])+low[l][:,i].dot(C[k][:,j])
    cur=mat(6,6,lambda i,j:Rdown(*pairs[i],*pairs[j]))
    check(cur-cur.T)
    check(cur[0,5]-cur[1,4]+cur[2,3])
    def R(i,j,k,l):
        if i==j or k==l:return 0
        return (-1 if (i>j)^(k>l) else 1)*cur[pairs.index(tuple(sorted((i,j)))),pairs.index(tuple(sorted((k,l))))]
    ric=mat(4,4,lambda j,l:sum(inv[i,k]*R(i,j,k,l) for i,k in product(ix,repeat=2)))
    check(ric-2*(1-z)*F*inv*F.T+g*F2/2)
    check((inv*ric).trace())
    assert reduce((ric+2*(1-z)*F*inv*F.T-g*F2/2)[2,2])!=0
    biv=mat(6,6,lambda i,j:inv.extract(pairs[i],pairs[j]).det())
    K=reduce(4*(simp(biv*cur)**2).trace())
    J=reduce((simp(inv*ric)**2).trace())
    check(J-4*(1-z)**2/g0**4)
    r=z*x*x
    check(K-8*(6*(1-15*r+15*r*r-r**3)-12*(1-z)*(1-10*r+5*r*r)+(1-z)**2*(7-34*r+7*r*r))/g0**6)
    def kul(i,j,k,l):
        return g[i,k]*ric[j,l]-g[i,l]*ric[j,k]+g[j,l]*ric[i,k]-g[j,k]*ric[i,l]
    Weyl=simp(cur-mat(6,6,lambda i,j:kul(*pairs[i],*pairs[j]))/2)
    check(4*(simp(biv*Weyl)**2).trace()-K+2*J)
    # Integrate after r=a*x. Hermite reduction, with a symbolic parameter.
    from sympy.integrals.rationaltools import ratint_ratpart
    b=sy.Symbol('b')
    def split(t):
        num,den=reduce((v*g0*t).subs(x,b/a)/a).as_numer_denom()
        Q,L=ratint_ratpart(sy.Poly(num,b,domain='EX'),sy.Poly(den,b,domain='EX'),b)
        check(Q.diff(b)+L-num/den)
        return reduce(Q.subs(b,a)-Q.subs(b,-a)),reduce(L)
    ae,be=split(K-4*J)
    check(ae+16);check(be)
    aj,bj=split(J)
    check(aj-(1-z)**2*(5+3*z)/v)
    check(bj-3*v*(1-z)**2/(2*a*(1+b*b)))
    check((p*F2.diff(x)).subs(x,1));check((p*F2.diff(x)).subs(x,-1))
    check(inv[3,3]-g0/(v*v*p)+4*z*(y-1)/(v*v*g0*(y+1)))
    print('PASS 4D coordinates, 36 curvature pair entries, Einstein, Maxwell, Bianchi, K, J, Weyl, F^2, inverse symbol')
    print('PASS Hermite reduction of Euler and J integrals, heat divergence flux. REJECT reversed stress')
    # Strip exp(n*u)*((y-1)/(y+1))**(n/2).
    dh=sy.Matrix([n,n/f,0,0])
    def diff(Y,k):return Y.diff(xx[k])+dh[k]*Y
    def grad(t):return sy.Matrix([diff(t,k) for k in ix])
    def div(one):return reduce(sum(diff((g0*inv*one)[k],k) for k in ix)/g0)
    def lie(X):
        dX=sy.Matrix.hstack(*[diff(X,i) for i in ix])
        return simp(g*dX+dX.T*g+sum((g.diff(xx[i])*X[i] for i in ix),sy.zeros(4)))
    def gauge(h):
        mixed=simp(inv*h)
        tr=reduce(mixed.trace())
        check(tr)
        return sy.Matrix([sum(diff(g0*mixed[i,j],i) for i in ix)/g0-(mixed*C[j]).trace() for j in ix])
    check(div(dh))
    tt=g0*dh*dh.T
    check(gauge(tt))
    check(tt*inv*F+F*inv*tt)
    h0=(y+n)
    alpha=1+n*h0/f
    X=sy.Matrix([-alpha/n,h0,0,2*a*((y-1)*alpha-h0)/(n*v)])
    check(lie(X)-2*(1-1/n**2)*tt)
    check(-F*X-grad((1-z*x*x)*h0/(g0*n)))
    H=sy.Function('H')(x)
    Y=sy.eye(4)[:,3]+H*inv*dh
    photon=simp(-F*Y+grad(A[3]))
    check(photon-(A[3]+(1-z*x*x)*H/g0**2)*dh)
    check(div(photon))
    check(gauge(lie(Y))-dh*(2*a*v*p/g0**2+(p*H.diff(x)/g0).diff(x)-2*(1-z)*H/g0**2))
    assert reduce(gauge(lie(sy.eye(4)[:,3]))[0])!=0
    # TT transport and opposite frequency contraction, valid as bilinear pairing.
    horizontal=sy.eye(4)[:,:2]
    horizontal[3,0]=-w
    check(horizontal.T*(y*tt+f*(diff(tt,1)-C[1].T*tt-tt*C[1])/2-n*tt/2)*horizontal)
    print('PASS arbitrary n disk photon, tensor and axial gauge identities. REJECT uncompensated rotation')
if __name__=='__main__':geometry()
