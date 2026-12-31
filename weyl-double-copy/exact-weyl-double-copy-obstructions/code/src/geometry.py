"""Cotangent-frame Koszul curvature. Rows are one-forms, ordered l,n,m,mbar.
No spin-coefficient table. The curvature is evaluated on dual frame vectors."""
import sympy as s
from itertools import combinations as choose
I=range(4)
pairs=list(choose(I,2))
triples=list(choose(I,3))
eta=s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,1,0]])
def red(x):return s.factor(s.cancel(x))
def check(x):
    y=red(x)
    assert y==0,y
def wedge(a,b):return a*b.T-b*a.T
def forms(E):
    l,n,m,mb=[E.row(i).T for i in I]
    return -wedge(n,mb),(wedge(m,mb)-wedge(l,n))/2,wedge(l,m)
def exterior(X,B):
    return s.Matrix([sum(s.diff(B[j,k],X[i]) for i,j,k in [(a,b,c),(b,c,a),(c,a,b)]) for a,b,c in triples])
def multiplier(X,B):
    T=s.Matrix([[sum(int(i==n)*B[j,k] for i,j,k in [(a,b,c),(b,c,a),(c,a,b)]) for n in I] for a,b,c in triples])
    return (-T.inv()*exterior(X,B)).applyfunc(red)
def defect(X,O):
    return [red(s.diff(O[b],X[a])-s.diff(O[a],X[b])) for a,b in pairs]
def frame(X,E):
    V=E.inv().applyfunc(red)
    def der(a,f):return sum(V[i,a]*s.diff(f,X[i]) for i in I if V[i,a]!=0)
    # [e_a,e_b]^c, and <nabla_a e_b,e_c>
    C={(a,b,c):red(sum(E[c,i]*(der(a,V[i,b])-der(b,V[i,a])) for i in I if E[c,i]!=0)) for a in I for b in I for c in I}
    L=lambda a,b,c:sum(C[a,b,i]*eta[i,c] for i in I)
    G={(a,b,c):red((L(a,b,c)-L(b,c,a)+L(c,a,b))/2) for a in I for b in I for c in I}
    H={(a,b,c):sum(G[a,b,i]*eta[i,c] for i in I) for a in I for b in I for c in I}
    def R(a,b,c,d):
        return red(der(c,G[d,b,a])-der(d,G[c,b,a])+sum(H[d,b,i]*G[c,i,a]-H[c,b,i]*G[d,i,a]-C[c,d,i]*G[i,b,a] for i in I))
    Rm=s.Matrix([[R(a,b,c,d) for c,d in pairs] for a,b in pairs])
    assert Rm==Rm.T or (Rm-Rm.T).applyfunc(red)==s.zeros(6)
    def get(a,b,c,d):
        if a==b or c==d:return 0
        return (-1)**(int(bool(a>b))+int(bool(c>d)))*Rm[pairs.index(tuple(sorted((a,b)))),pairs.index(tuple(sorted((c,d))))]
    Ric=s.Matrix(4,4,lambda b,d:red(sum(eta[a,c]*get(a,b,c,d) for a in I for c in I if eta[a,c])))
    return (E.T*Ric*E).applyfunc(red),quartic(Rm,eta)
def quartic(Rm,gi,E=s.eye(4)):
    y=s.Symbol('Y')
    A,B,C=forms(E)
    U=gi*(C-2*y*B+y*y*A)*gi
    V=s.Matrix([U[p] for p in pairs])
    poly=s.Poly((V.T*Rm*V)[0],y)
    return [red(poly.nth(i)) for i in range(5)]
def RT():
    r,u,z,b,m=s.symbols('r u z b m')
    X=[r,u,z,b]; f=lambda n:s.Function(n)(u,z,b)
    P,K=f('P'),f('K')
    H=K/2-r*P.diff(u)/P-m/r
    E=s.Matrix([[0,1,0,0],[1,H,0,0],[0,0,r/P,0],[0,0,0,r/P]])
    ric,c=frame(X,E)
    k=2*(P*P.diff(z,b)-P.diff(z)*P.diff(b))
    def evalK(x):return red(s.sympify(x).subs(K,k).doit())
    for i in I:
        for j in I:
            target=(2*P**2*K.diff(z,b)+12*m*P.diff(u)/P)/(2*r**2) if i==j==1 else 0
            check(evalK(ric[i,j]-target))
    A=P*K.diff(z); ca=(P**2*K.diff(z)).diff(z)/2; cb=-P**2*(P.diff(z,z)/P).diff(u)
    for x,y in zip(c,[0,0,-6*m/r**3,2*A/r**2,ca/r**2+cb/r]):check(evalK(x-y))
    print('RT Ricci and quartic OK')
    U,V,W=forms(E)
    Q,g=f('Q'),f('g')
    for Y in [s.Function('B')(*X),Q/r**2]:
        Z=s.Function('C')(*X) if Y!=Q/r**2 else g/r+P*Q.diff(z)/(2*r**2)
        print('aligned',list(exterior(X,Y*V+Z*W).applyfunc(red)))
    A,ca,cb=f('A'),f('ca'),f('cb')
    Y=s.Function('Y')(*X)
    B=-6*m*U/r**3+2*A*V/r**2+(ca/r**2+cb/r)*W
    O=multiplier(X,B)
    J=cb+A*A/(6*m)
    print('radial log derivative',O[0])
    check((O[0]+ca/(r*(ca+r*J))).subs(ca,(P*A).diff(z)/2))
    X0,J0=f('X'),f('J')
    eqs=exterior(X,X0*(J0+ca/r)*B)
    eqRUbar=s.Poly(red(eqs[1]*r**5),r)
    check(eqRUbar.nth(0)-24*m*m*X0*ca/P)
    check(eqRUbar.nth(1)-9*m*(2*m*J0-K*ca)*X0/P)
    for eq in eqs:
        coeff=s.Poly(red(eq*r**5),r)
        print('r^5 dF coeff0,1,2:',[red(coeff.nth(i)) for i in range(3)])
    # T_u=U_zz+2 L_z U_z. Vacuum imposes U=-(h_b-2hL_b)/(6m).
    L=f('L'); h=s.Function('h')(u,b)
    U=-(h.diff(b)-2*h*L.diff(b))/(6*m)
    check(6*m*(U.diff(z,z)+2*L.diff(z)*U.diff(z))-h*(2*s.exp(2*L)*L.diff(z,b)).diff(z)/s.exp(2*L))
    P0=(z+b)**s.Rational(3,2)
    for mass in (0,1):
        D={K:-3*(z+b),P:P0,m:mass}
        sub=lambda x:red(s.sympify(x).subs(D).doit())
        C=[sub(t) for t in c]
        assert ric.applyfunc(sub)==s.zeros(4)
        print('RT sample',mass,C)
        if mass==0:
            B0=(V+C[4]/C[3]*W).applyfunc(sub)
        else:
            B0=(C[2]*forms(E)[0]+C[3]*V+C[4]*W).applyfunc(sub)
        om=multiplier(X,B0)
        print('d omega',defect(X,om))
        assert any(defect(X,om))
def NK():
    u,v,z,b=s.symbols('u v z b')
    X=[u,v,z,b]; x=(z+b)/2
    M=s.Function('M')(u,z,b)
    c=1/(s.sqrt(2)*x**s.Rational(1,4))
    E=s.Matrix([[x,0,0,0],[M,1,0,0],[0,0,c,0],[0,0,0,c]])
    ric,C=frame(X,E)
    Q=M.diff(z); sig=8*x*x*Q.diff(z)/3+2*x*Q
    eq=4*x*M.diff(z,b)+M.diff(z)+M.diff(b)
    print('NK Ricci/eq',ric.applyfunc(lambda e:red(e/eq)),'quartic',C)
    check(ric[0,0]-s.sqrt(x)*eq)
    for i in I:
        for j in I:
            if i+j:check(ric[i,j])
    for m,n in zip(C,[0,0,3*x**(-s.Rational(3,2))/4,0,3*x**(-s.Rational(5,2))*sig/4]):check(m-n)
    check(sig.diff(b)-3*sig/(4*x)+Q/2-2*x*eq.diff(z)/3)
    U,V,W=forms(E)
    a,h,Y=[s.Function(n)(*X) for n in ['a','h','Y']]
    for B in [-2*a*V/x+h*W/(x*c),-(U+sig*W/x)*Y/c]:
        print('NK dF',list(exterior(X,B).applyfunc(red)))
    print('NK sample sigma',red(sig.subs(M,-(z-b)**2/4-x*x/2).doit()))
if __name__=='__main__':RT();NK()
