"""Independent algebra checks of the local formulas."""
from fractions import Fraction as Q
import itertools as it
import sympy as s
I=range(3)
def zero(x):
    if s.cancel(s.expand(x))!=0: raise ValueError(x)
def require(x):
    if not x: raise ValueError("arithmetic check")
def matrix_test():
    # Normal coordinates of g0. A can be any trace-free TT value, not just infinitesimal.
    t=s.symbols('t',positive=True)
    a,b,c,d,e=s.symbols('a:e')
    A=s.Matrix([[a,b,c],[b,d,e],[c,e,-a-d]])
    g=s.symbols('x:3')
    H=s.Matrix(3,3,lambda i,j:s.Symbol('D'+str(min(i,j))+str(max(i,j))))
    def numer(i,j,k,w):
        return 2*(int(j==k)*w[i]+int(i==k)*w[j]-int(i==j)*w[k])
    def C(i,j,k):return numer(i,j,k,g)/t
    def DC(l,i,j,k):return (numer(i,j,k,H.row(l))-g[l]*C(i,j,k))/t
    shift=s.Matrix(3,3,lambda i,j:sum(DC(l,i,j,l)-DC(j,i,l,l)+
        sum(C(l,r,l)*C(i,j,r)-C(j,r,l)*C(i,l,r) for r in I) for l in I))
    R=s.Symbol('R')
    scalar=(R+s.trace(shift))/t**4
    zero(scalar-(R*t-8*s.trace(H))/t**5)
    k=-s.eye(3)*t**4/3-t**-2*A
    trace=s.trace(k)/t**4
    zero(trace+1)
    ham=scalar+trace**2-s.trace(k*k)/t**8
    zero(ham*t**5-(-8*s.trace(H)+R*t+2*t**5/3-s.trace(A*A)/t**7))
    for j in I:
        def divergence(m):
            # TT derivative contractions vanish before the connection change.
            return sum(m*g[i]*A[i,j]/t-sum(C(i,i,l)*A[l,j]+C(i,j,l)*A[i,l] for l in I) for i in I)
        zero(divergence(-2))
        require(s.expand(divergence(-1))!=0)
    # Opposite invariant frames, variable gradients of conformal factor retained.
    n=s.symbols('nu')
    G=[s.Matrix(3,3,lambda j,k:n*s.LeviCivita(i,k,j)/2) for i in I]
    S=s.diag(a,d,-a-d)
    def comm(B,D):return B*D-D*B
    def curl(M):return s.Matrix(3,3,lambda i,j:M[(i+1)%3][(i+2)%3,j]-M[(i+2)%3][(i+1)%3,j])
    for sign,T in [(1,S),(-1,A)]:
        M=[sign*comm(B,T) for B in G]
        for j in I:zero(sum(M[i][i,j] for i in I))
        for x in curl(M)+sign*3*n*T/2:zero(x)
    grad=[2*g[i]*S/t+s.Matrix(3,3,lambda j,k:sum(C(i,j,r)*S[r,k]+C(i,k,r)*S[j,r] for r in I)) for i in I]
    for x in curl(grad).diagonal():zero(x)
    for i in I:
        j,k=(i+1)%3,(i+2)%3
        D=2*comm(A,G[i])
        zero(s.trace(S*D)-2*n*(S[j,j]-S[k,k])*A[j,k])
        zero(s.trace(S*2*comm(D,G[i]))+2*n**2*(S[j,j]-S[k,k])*(A[j,j]-A[k,k]))
    print('nonlinear conformal Ricci trace, Hamiltonian, all momentum components, TT, curl and conjugation OK')
def jets():
    # Differentiate physical rates (H p,H n), not the normalized formulas plus a scale correction.
    n=s.Rational(1,128)
    P=s.symbols('p:3')
    N=s.symbols('n:3')
    E=[];B=[];rhs=[]
    for i in I:
        j,k=(i+1)%3,(i+2)%3
        r=(N[i]**2-(N[k]-N[j])**2)/2
        E.append(r+P[i]*(P[j]+P[k]))
        B.append(((N[i]+N[k]-N[j])*(P[i]-P[k])+(N[i]+N[j]-N[k])*(P[i]-P[j]))/2)
        rhs.append(P[i]*sum(P)+r)
    rhs.extend((sum(P)-2*P[i])*N[i] for i in I)
    def dot(u,v):return sum(x*y for x,y in zip(u,v))
    def time(f):return dot(rhs,[s.diff(f,x) for x in P+N])
    wt=time(dot(E,E)-dot(B,B));zt=time(dot(E,B))
    def lower(x):
        # Exact algebraic sign comparison via rational intervals for sqrt(65545).
        x=s.expand(x)
        rad=s.sqrt(65545)
        b=x.coeff(rad);a=s.expand(x-b*rad)
        require(a.is_Rational and b.is_Rational)
        from math import isqrt
        D=10**30;l=isqrt(65545*D*D)
        endpoints=[a+b*i/D for i in (l,l+1)]
        return min(map(abs,endpoints)) if endpoints[0]*endpoints[1]>0 else 0
    for word in it.product([1,2],repeat=3):
        u=s.Rational(3,2)
        for t in reversed(word):u=t+1/u
        S=[s.sqrt(65545)/256*(x/(1+u+u*u)-s.Rational(1,3)) for x in (-u,u+1,u*u+u)]
        p=[x+s.Rational(1,3) for x in S]
        zero(sum(p)-1);zero(dot(p,p)-1-3*n**2/2)
        sub=dict(zip(P+N,p+[n]*3))
        w,v,*EB=[s.expand(x.xreplace(sub)) for x in [wt,zt,*E,*B]]
        el,mag=EB[:3],EB[3:]
        gaps=[]
        for i,j in [(0,1),(1,2),(2,0)]:
            T=[int(l==i)-int(l==j) for l in I]
            f=dot(T,S)
            h=2*f/(8+60*n**2)
            H=[-4*n**2*(S[l-1]-S[l-2])*(T[l-1]-T[l-2])/(8+60*n**2) for l in I]
            zero(sum(H)+6*n**2*h)
            de=[s.expand(-2*H[l]-2*sum(H)-2*n**2*h+(1-2*p[l])*(T[l]-6*h*S[l])) for l in I]
            db=[s.expand(-8*h*mag[l]-3*n*T[l]/2) for l in I]
            zero(sum(de));zero(sum(db))
            gaps.append(lower(w*(dot(el,db)+dot(mag,de))-2*v*(dot(el,de)-dot(mag,db))))
        out=[lower(w),min(lower(el[j]-el[j-1]) for j in I),min(gaps)]
        require(all(10000*x>y for x,y in zip(out,[5900,680,24])))
        print(''.join(map(str,word)),'floors x 1e-10',*[int(x*10**10) for x in out])
def active():
    # A nonconstant exact incoming example, with both repeated brackets and X_b log c nonzero.
    x,y,z=s.symbols('x y z');coord=[x,y,z]
    p=[s.Rational(j,19) for j in (-6,10,15)]
    b,i,k=p
    S=[x+y+(i-k+1)*z,-(b-k)*y/(i-k)+(k-b)*z+(k-b)*x*y/(i-k),-(b-i)*x/(k-i)+(b-i)*z]
    F=[2*x+3*y,-x,-x-3*y]
    U=[s.Matrix(r)*s.exp(t-f) for r,t,f in zip([[0,0,1],[1,0,0],[0,1,x]],S,F)]
    def der(X,f):return sum(a*s.diff(f,u) for a,u in zip(X,coord))
    def bracket(X,Y):return Y.jacobian(coord)*X-X.jacobian(coord)*Y
    def dual(U):return s.Matrix.hstack(*U).inv()
    def mom(U,F,p):
        B=dual(U)
        return [s.simplify(sum((p[l]-p[j])*((B*bracket(U[j],U[l]))[l]+der(U[j],F[l])) for l in I)) for j in I]
    require(mom(U,F,p)==[0]*3)
    a=1/(1+2*b)-1
    P=[-b*(1+a),(i+2*b)*(1+a),(k+2*b)*(1+a)]
    B=dual(U);c=s.simplify((B*bracket(U[1],U[2]))[0])
    logc=sum(S)-2*S[0]+2*F[0]
    zero(s.simplify(c-s.exp(logc)))
    require(der(U[0],logc)!=0)
    G=[s.expand(f+(t+v)*(logc-2*F[0])) for f,t,v in zip(F,P,[1,-1,-1])]
    tilt=s.zeros(3,1)
    for j,l,sign in [(1,2,1),(2,1,-1)]:
        A=(B*bracket(U[j],U[0]))[0]
        u=s.simplify(-a*(der(U[j],logc)+2*A)/(sign*c*(P[0]-P[l])))
        require(u!=0 and s.simplify(A)!=0)
        tilt+=u*U[l]
    require(mom([U[0]+tilt,*U[1:]],G,P)==[0]*3)
    require(all(t!=0 for t in mom(U,G,P)))
    print('coordinate bracket test, all three outgoing momentum rows, untilted control OK')
def costs():
    for u,expected in [(Q(21,13),'55/21 55/8 157/8 259/5 259/2'),(Q(7,5),'19/7 36/5 12 36 91')]:
        p=[x/(1+u+u*u) for x in (-u,u+1,u*u+u)]
        d=[Q(1)]*3
        for target in map(Q,expected.split()):
            j=p.index(min(p));b=p[j];dt=-d[j]/(6*b)
            require(dt>=Q(1,2))
            d=[x+6*t*dt for x,t in zip(d,p)]
            require(d[j]==0 and sorted(d)[1]==target)
            out=[(-b if i==j else x+2*b)/(1+2*b) for i,x in enumerate(p)]
            for t,sl in [(-1,p),(0,p),(1,out)]:
                r=[x+6*a*t/50 for x,a in zip(d,sl)]
                require(0<=r[j]<=Q(12,100) and min((sum(r)-x)/2 for x in r)>=1)
                require(sorted(r)[1]>=Q(88,100) and (not t or min(r)>=Q(2,100)))
            p=out
    # A coefficient of d_3 J_{3,2}^1 in the 12 shear equation at an incoming gap end.
    d=Q(6*100,10101*50)
    require(2*d-Q(1,100)<0)
    print('10 named cores OK, counterexample u=100, exponent',2*d-Q(1,100))
    for n in [2,128,2**60]:
        k=2*n
        require(-Q(k,n)**2==-4 and sum((-4)**j for j in range(25))>10**14)
    print('Neumann modes diverge, exact normalized inverse 1/5')
def constants():
    q=Q
    require(3*sum(2**j for j in range(11))<10**6)
    require(4*(q('1.12')+3*q('.66')**2)<q('3.12')**2 and 4*20<81)
    rate=q(2,3)+q('3.12')+(25+q('3.12')**2)/8
    require(rate<q('8.2'))
    require(2*80*10**30*80000**2*10**6<10**65)
    require(2*80*2*80000<10**10 and 80000*10**6<10**129)
    require(q('8.5')*1088+166*q('2.31')<10000 and 4342*q('2.303')<10000)
    require(4749*q('2.30')>10000)
    require(9**2*2*10**12*sum(48**j for j in range(11))<10**38)
    require(q('.59')**2*q('.068')>q('.02'))
    require(2*q('.0024')/128**2>q(1,10**7) and 2*q('.0024')/(3*128**3)>q(1,10**10))
    require(2+1002+911-3700 < -1700)
    print('Sobolev, production, bootstrap and pivot slack OK, rate bound',rate)
def run():
    matrix_test();jets();active();costs();constants()
if __name__=='__main__':run()
