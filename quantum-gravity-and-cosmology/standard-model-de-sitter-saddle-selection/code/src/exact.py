"""Exact independent checks. No external files or floating point."""
import itertools as it
import sympy as s
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Run without -O")
def zero(*exprs):
    for e in exprs:
        assert s.cancel(e)==0,e
u,r,N,G,a,b,x,p,q,m=s.symbols('u r N G a b x p q m')
def heat():
    c,v,d=s.symbols('chi v d')
    # traces of 1, E, E^2, Omega^2, where Lambda=1 and Riemann^2=t
    t=s.Symbol('t')
    def a4(rank,E,E2,omega):
        y=s.expand(((72+2*t)*rank+240*E+180*E2+30*omega)/360)
        return s.expand(2*c*y.coeff(t)+s.Rational(3,2)*v*y.subs(t,0))
    grav=a4(10,-4,3*t,-6*t)-2*a4(4,4,4,-t)
    vector=a4(4,-4,4,-t)-2*a4(1,0,0,0)
    scalar=a4(1,-s.Rational(2,3),s.Rational(4,9),0)
    weyl=-a4(4,-4,4,-t/2)/2
    zero(grav-106*c/45+87*v/5,vector+13*c/90+2*v/5,
         scalar-c/90+v/30,weyl-7*c/360+v/10)
    print("heat:",grav,scalar,weyl,vector)
    for w,g,exp in [(45,12,d/2-37*c/48+161*v/12),(48,13,d/2-131*c/180+413*v/30)]:
        e=s.expand((d-grav-4*scalar-w*weyl-g*vector)/2)
        zero(e-exp)
        print(w,g,e,[e.subs(dict(zip([d,c,v],z))) for z in
                        [(10,2,1),(6,4,s.Rational(2,3)),(8,3,s.Rational(3,4)),(4,4,v)]])
    # Substitute a tracefree diagonal Hermitian deformation in an adapted frame.
    L,H,alpha=s.symbols("Lambda H alpha")
    f=m*L/2
    # F_- varies as (-f H,+f H), |h|^2=4H^2.
    shift=64*s.pi*G*(2*f**2*H**2)/(4*s.pi*alpha*4*H**2)
    zero(-2*L+shift+2*L*(1-G*L*m*m/alpha))
    # Product radii squared (1+-H)/L, each sphere has flux m
    I=-2*s.pi/(G*L)*(1+H**2)+s.pi*m*m/(2*alpha)*((1-H)/(1+H)+(1+H)/(1-H))
    zero(s.diff(I,H,2).subs(H,0)/2+2*s.pi/(G*L)*(1-G*L*m*m/alpha))
    print("KE shift",shift,"product quadratic",s.factor(s.diff(I,H,2).subs(H,0)/2))

def lattice():
    # Physical fluxes, not weights generated from an assumed norm formula.
    # lambda_i is the diagonal colour flux, t the upper weak eigenvalue.
    def charges(l,t,y,X):
        return ([i+j+y/6+X/3 for i in l for j in (t,-t)]+
                [-i-2*y/3-X/3 for i in l]+[-i+y/3-X/3 for i in l]+
                [j-y/2-X for j in (t,-t)]+[X+y,X])
    def test(v,l,t,y,X):
        c=charges(l,t,y,X)
        assert all(i.denominator==2 for i in c) and (y/2+t).denominator==1
        assert sum(l)==0
        assert sum(v)==2*X
        assert all((i-(y-(X-F(3,2)))/3).denominator==1 for i in l)
        idx=[(4*i**2-1)/8 for i in c]
        k=[i-F(3,2) for i in c]
        # Dimensions by H^0 or Serre duality, including the two empty twists.
        h=[(j+1)*(j+2)//2 if j>=0 else ((-j-1)*(-j-2)//2 if j<=-3 else 0) for j in k]
        assert idx==h and sum(h)==2*(sum(i*i for i in v)-1)
        if (X-F(3,2))%3==0: assert sum(h)>=4
        if not any(l) and y==t==0 and abs(X)==F(3,2):
            assert h==[0]*12+[1]*4
        return sum(h)
    units=set()
    count=0
    for v in it.product(range(-3,4),repeat=5):
        if sum(v)%2==0: continue
        X,y,t=F(sum(v),2),F(-v[3]-v[4]),F(v[3]-v[4],2)
        l=[(2*X+y)/3-j for j in v[:3]]
        if test(v,l,t,y,X)==0:
            units.add(v)
            print("unit",v,"X,Y,t,lambda",*map(str,[X,y,t]+l),"residue",(int(y)%6,int(X-F(3,2))%3))
        count+=1
    assert len(units)==10
    print("odd lattice cube",count,"units",len(units))
    grid=[]
    for j,k,h,i1,i2 in it.product(range(-3,4),repeat=5):
        X,y,t=F(j,2),F(k),F(h,2)
        l=[F(i1,3),F(i2,3),F(-i1-i2,3)]
        if (t+y/2).denominator!=1 or any(z.denominator!=2 for z in charges(l,t,y,X)): continue
        v=[(2*X+y)/3-i for i in l]+[t-y/2,-t-y/2]
        assert all(z.denominator==1 for z in v)
        grid.append(test(v,l,t,y,X))
    print("physical box",len(grid),"units",grid.count(0))
    assert len(grid)==580 and grid.count(0)==10
    # Enumerate subgroups by saturation under adjoining a generator.
    sub={frozenset({(0,0)})}
    for i,j in it.product(range(6),range(3)):
        for H in list(sub):
            sub.add(frozenset(((u+i*t)%6,(w+j*t)%3) for u,w in H for t in range(6)))
    for H in sorted(sub,key=lambda h:(len(h),sorted(h))):
        assert ((0,1) in H)==((0,2) in H)
        assert ((1,1) in H)==((5,2) in H)
        print("kernel",sorted(H),"unit count",6*((0,1) in H)+4*((1,1) in H))
    assert len(sub)==12

def roots(f,lo,hi):
    P=s.Poly(f,u,domain=s.QQ)
    while P.eval(lo)==0: P=P.exquo(s.Poly(u-lo,u))
    while P.eval(hi)==0: P=P.exquo(s.Poly(u-hi,u))
    seq=s.sturm(P.as_expr(),u)
    def changes(t):
        sig=[s.sign(h.subs(u,t)) for h in seq if h.subs(u,t)!=0]
        return sum(i!=j for i,j in zip(sig,sig[1:]))
    return changes(lo)-changes(hi)
def geometry():
    W=N*N-r*r
    Q=r**4/3+(1-2*N*N)*r*r+N*N-N**4-4*x*a*b
    f=Q/W
    h=a*(N-r)/(N+r)+b*(N+r)/(N-r)
    E=s.diff(h,r)/(2*N)
    B=-h/W
    stress=x*(E**2-B**2)
    fp=s.diff(f,r)
    # radial, fibre and either horizontal Ricci component
    rr=-s.diff(fp,r)/2+fp*r/W+2*f*N*N/W**2
    hh=1/W-2*N*N*f/W**2+fp*r/W+f/W
    zero(rr-1-stress,hh-1+stress,s.diff(W*s.diff(h,r),r)-4*N**2*h/W,
         stress+4*x*a*b/W**2)
    print("Einstein-Maxwell frame OK")
    P=u**4+4*u**3-6*u**2+12*u-3
    shape=3*(1+4*u-u*u)/(8*u*(3-u*u))
    C=shape**2*(u**4/3-2*u*u-1)+shape*(1+u*u)
    zero(((2*N*s.diff(Q,r)+W).subs(r,N*u)).expand().subs(N**2,shape),
         (Q.subs(r,N*u)+4*x*a*b).subs(N**2,shape)-C,
         C-3*(1-u*u)*(1+4*u-u*u)*P/(64*u*u*(3-u*u)**2))
    t=s.Symbol('t')
    # Check the n=1 double-root parametrization of 1511.08496 F.6, F.15.
    r02=3*(1+4*u-u*u)/((1-u*u)*(6-u*u)+4*u**3)
    w=3*r02/((6-u*u)*r02-3)
    zero(w-shape,4*u*(3-u*u*r02)-(1-u*u)*((6-u*u)*r02-3),
         (Q.subs(r,N*u*t)+4*x*a*b).subs(N**2,shape)-C-
         shape**2*u**2*(1-t*t)*(3-r02*u**2*t**2)/(3*r02))
    print("symmetric bolts, Chrusciel-Horzinger n=1 metric match OK")
    R=((1+u)/(1-u))**2
    sol=s.solve([2*h.subs(r,-N*u)+p,2*h.subs(r,N*u)+q],[a,b])
    # R is the ratio of the two reciprocal bolt factors in h.
    X=s.factor(C/(4*sol[a]*sol[b]))
    K=3*(1+4*u-u*u)*P/((3-u*u)**2*(1-u*u))
    T=4*u*u/(1+u*u)**2
    zero(X-K/((p+q)**2*T-(p-q)**2))
    print("quantized x",X)
    assert roots(P,0,1)==1 and P.subs(u,s.Rational(1,4))<0<P.subs(u,s.Rational(3,8))
    assert s.rem(s.fraction(s.cancel(R**4-6*R**2-16*R+9))[0],P,u)==0
    assert {(i**4-6*i*i*j*j-16*i*j**3+9*j**4)%16 for i,j in it.product(range(1,16,2),repeat=2)}=={4}
    clw=sum(k*u**j for j,k in enumerate([48,-180,168,0,216,-840,1120,-784,312,-67,6]))
    assert roots(clw,s.Rational(31,64),s.Rational(1,2))==1
    # Maxwell action via integrated boundary term h W h' (in units pi/alpha).
    primitive=W*h*s.diff(h,r)/N
    diff=(primitive.subs(r,N*u)-primitive.subs(r,-N*u)).subs(sol)
    S=((p*R-q)**2+(q*R-p)**2)/(2*(R**2-1))
    zero(diff-S)
    V=64*shape**2*u*(1-u*u/3)
    zero(s.diff(S,u)-s.diff(V,u)/(8*X))
    print("Maxwell integral and envelope identity OK")
    for j,k in [(1,-1),(1,1),(3,-1),(3,1),(5,1)]:
        f=s.factor(X.subs({p:s.Rational(j,2),q:s.Rational(k,2)}))
        g=s.factor(s.diff(f,u))
        num,den=s.fraction(g)
        folds=roots(num,0,1)
        assert folds==int(j==5)
        print("2p,2q",j,k,"derivative roots",folds,"poles",roots(s.fraction(f)[1],0,1),
              "endpoints",s.limit(f,u,0,dir='+'),s.limit(f,u,1,dir='-'))
        if j==5:
            factor=sum(c*u**i for i,c in enumerate([-39,144,-876,-32,4389,-2736,-536,2064,-1989,-32,324,-48,7]))
            zero(g-3*u*(u*u+1)*factor/(2*(1-u*u)**2*(3-u*u)**3*((1+u*u)**2-9*u*u)**2))
            l,right=s.Rational(1,2),s.Rational(51,100)
            assert roots(den,l,right)==0 and g.subs(u,l)<0<g.subs(u,right)
            assert f.subs(u,l)>0 and roots(s.fraction(f)[0],l,right)==0
            print("positive fold bracket",l,right,"endpoint derivatives",g.subs(u,l),g.subs(u,right))
        if k==1 and j in [1,3]:
            assert f.subs(u,s.Rational(1,2))==({1:s.Rational(75,16),3:s.Rational(25,13)}[j])
def asymmetric():
    # Allow a linear mass term in Q. t=rho/N and Q/N^2=F(t).
    t,k,d,L,J,M=s.symbols('t k d L J M')
    y,z=(k-d)/2,(k+d)/2
    F=L*t**4/3+(1-2*L)*t*t+J*t+1-L-M
    j=s.cancel((F.subs(t,y)-F.subs(t,z))/d+J)
    R=F.subs(J,j)
    fp=s.diff(R,t)
    H=fp.subs(t,y)-(1-y*y)/2
    K=fp.subs(t,z)+(1-z*z)/2
    zero(H+K-k*d*(4*L*d-3)/6,(K-H).subs(L,3/(4*d))-(4*d+k*k-4)/2)
    cv=(L*R.subs(t,y).subs(M,0)).subs(L,3/(4*d)).subs(d,1-k*k/4)
    zero(cv-3*(4-k*k)*(36-k*k)/4096)
    h=a*(1-t)/(1+t)+b*(1+t)/(1-t)
    for i in [-1,1]:
        sol=s.solve([2*h.subs(t,y)+s.Rational(1,2),2*h.subs(t,z)+s.Rational(i,2)],[a,b])
        ab=s.factor((sol[a]*sol[b]).subs(d,1-k*k/4))
        X=s.factor(cv/(4*ab))
        zero(X-(-3 if i==-1 else 3*(20-k*k)**2/256))
        print("unequal bolts sign",i,"x",X)

if __name__=='__main__':
    print("SymPy",s.__version__)
    heat()
    lattice()
    geometry()
    asymmetric()
    print("EXACT_OK")
