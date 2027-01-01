"""Giusto, Ross & Saxena arXiv:0708.3845, (3.64), (4.17), (4.22), sec. 6.1.
d = paper's p, c = rho_0, e = n^2-1, X=q*sinh(delta_1)^2, Y=q*sinh(delta_5)^2.
Use n as a continuous parameter only to take the algebraic BPS limit.
"""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import sys
def raw(c,d,e,X,Y):
    q=c*(d+c)*e/(d-c*e)
    m2=c*c*e
    b2=(1+e)*c*c
    boost=(1+X/q)*(1+Y/q)
    P2=d*(d*d+m2)/(d+q)
    Qe2=q*(q*q+m2)/(d+q)*boost
    J2=b2*d*q*(d*q-m2)**2/(m2*(d+q)**2)*boost
    return q,P2,Qe2,J2
def regular(c,d,e,X,Y):
    # Analytic extension after canceling removable factors at e=0.
    z=c*(d+c)/(d-c*e)
    q=z*e
    return q,d*(d-c*e),(z*z*e+c*c)*(q+X)*(q+Y)/((d+q)*z),c*c*(1+e)*d*(q+X)*(q+Y)/z
if sys.argv[1]=='exact':
    import sympy as s
    c,d,e,X,Y=s.symbols('c d e X Y',positive=True)
    print("SymPy",s.__version__)
    for a,b in zip(raw(c,d,e,X,Y),regular(c,d,e,X,Y)):
        assert s.cancel(a-b)==0
    q,P2,Qe2,J2=regular(c,d,s.S.Zero,X,Y)
    assert s.cancel(P2-d**2)==s.cancel(Qe2-c*X*Y/(c+d))==s.cancel(J2-P2*Qe2)==0
    assert s.cancel(c-d*Qe2/(X*Y-Qe2))==0  # (3.75), with (3.73)
    print("BPS limit P^2, Q_e^2, J^2:",*[s.factor(i) for i in [P2,Qe2,J2]])
    print('PASS rational identities and limit, including regularity condition')
else:
    import flint
    from flint import ctx,arb as A
    ctx.prec=int(sys.argv[1]);ctx.threads=1
    assert ctx.prec in (256,512)
    print("python-flint",flint.__version__,"FLINT",flint.__FLINT_VERSION__,"prec",ctx.prec)
    def eq(a,b):
        assert (a-b).contains(0) and abs(a-b)<A(2)**(45-ctx.prec)
    for n in range(2,7):
        c=A(1)/3;d=c*n*n+A(1)/7
        X=A(7)/11;Y=A(5)/3
        for a,b in zip(raw(c,d,n*n-1,X,Y),regular(c,d,n*n-1,X,Y)):
            eq(a,b)
        q,P,Q,J=regular(c,d,0,X,Y)
        eq(P,d*d);eq(Q,c*X*Y/(c+d));eq(J,P*Q)
        assert P>0 and Q>0 and J>0
    q,P,Q,J=regular(A(1),A(1),0,A(2),A(2))
    eq(P,A(1));eq(Q,A(2));eq(J,A(2))
    print("PASS n=2..6 and n=1 extension, sample P^2=1 Qe^2=2 J^2=2")
