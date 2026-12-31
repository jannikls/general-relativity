"""Direct coordinate calculation. t here denotes s, so d_t = d_s."""
if not __debug__:
    raise SystemExit("Assertions required; remove -O")
import sympy as sp
from functools import lru_cache

def verify():
    t,x,y,z = X = sp.symbols("s x y z", positive=True)
    A,c,P,Q,f = [sp.Function(n)(t,x) for n in ('A','c','P','Q','psi')]
    mu = sp.Symbol('mu', real=True)
    e = sp.exp
    M = mu**2*f**2
    N2 = c*c*e(2*A)
    m = sp.Matrix([[e(P),e(P)*Q],[e(P)*Q,e(-P)+Q**2*e(P)]])
    g = sp.diag(-N2,e(2*A),t*m)
    gi = sp.diag(-1/N2,e(-2*A),m.adjugate()/t)
    I = range(4)
    d = sp.diff
    def check(v):
        r = sp.cancel(sp.expand(v))
        assert r==0, r
    @lru_cache(None)
    def gamma(i,j,k):
        return sp.expand(sum(gi[i,b]*(d(g[b,j],X[k])+d(g[b,k],X[j])-d(g[j,k],X[b]))/2
                             for b in I if gi[i,b]!=0))
    @lru_cache(None)
    def R(i,j,k,l):
        return sp.expand(d(gamma(i,j,l),X[k])-d(gamma(i,j,k),X[l])
                         +sum(gamma(i,k,a)*gamma(a,j,l)-gamma(i,l,a)*gamma(a,j,k) for a in I))
    ric = sp.Matrix(4,4,lambda i,j:sp.expand(sum(R(a,i,a,j) for a in I)))
    scalar = sp.expand(sp.trace(gi*ric))
    G = (ric-g*scalar/2).applyfunc(sp.expand)
    u,w = d(f,t),d(f,x)
    b = e(-2*A)
    W = (u*u/N2-b*w*w-M)/2
    a = sp.Matrix([d(f,q) for q in X])
    T = a*a.T-g*((a.T*gi*a)[0]+M)/2
    T0 = (u*u+c*c*w*w+N2*M)/2
    T1 = (u*u+c*c*w*w-N2*M)/(2*c*c)
    for v in T-sp.diag(sp.Matrix([[T0,u*w],[u*w,T1]]),t*m*W):
        check(v)
    lt,lx = d(c,t)/c,d(c,x)/c
    def wave(h):
        return d(h,t,2)+(1/t-lt)*d(h,t)-c*c*(d(h,x,2)+lx*d(h,x))
    box = sum(gi[i,j]*(d(f,X[i],X[j])-sum(gamma(k,i,j)*a[k] for k in I)) for i in I for j in I)
    check(N2*(box-M/f)+wave(f)+N2*mu**2*f)
    check(T0-c*c*T1-N2*M)
    print("All covariant stresses and KG verified")
    H = A+sp.log(t)/4
    h = H+sp.log(c)
    def dot(i,j):
        return d(P,i)*d(P,j)+e(2*P)*d(Q,i)*d(Q,j)
    energy = (dot(t,t)+c*c*dot(x,x))/4
    check(G[0,0]-d(H,t)/t+energy)
    check(c*c*G[1,1]-d(h,t)/t+energy)
    check(G[0,1]-d(h,x)/t+dot(t,x)/2)
    check(G[0,0]-c*c*G[1,1]+lt/t)
    for i in (0,1):
        for j in (2,3):
            check(G[i,j])
    r = -(d(A,t,2)-lt*d(A,t)-c*c*(d(A,x,2)+d(lx,x)+lx*(d(A,x)+lx)))/N2
    k = 1/(4*t*t*N2)
    mean = r+k+lt/(2*t*N2)-(dot(t,t)-c*c*dot(x,x))/(4*N2)
    EP = wave(P)-e(2*P)*(d(Q,t)**2-c**2*d(Q,x)**2)
    EQ = wave(Q)+2*(d(P,t)*d(Q,t)-c*c*d(P,x)*d(Q,x))
    # Coefficients of P_ss and Q_ss are the tangent matrices of the orbit metric.
    for v in G[2:,2:]/t-m*mean-(m.diff(P)*EP+m.diff(Q)*EQ)/(2*N2):
        check(v)
    # Free vacuum data and the deterministic wave energy flux in the massless case.
    lam = sp.symbols("lambda",real=True)
    arg = lam*sp.log(t)
    vac = {P:sp.log(sp.cosh(arg)),Q:sp.tanh(arg),c:1,A:(lam**2-1)*sp.log(t)/4}
    for v in [EP,EQ,d(H,t)-t*energy,mean]:
        assert sp.simplify(sp.expand(v.subs(vac).doit()).rewrite(sp.exp))==0
    flux_test = d(t*energy,x)-d(t*dot(t,x)/2,t)+t*(EP*d(P,x)+e(2*P)*EQ*d(Q,x))/2
    check(flux_test.subs(c,1).doit())
    print("Gowdy constraints, orbit trace, two wave maps and lapse obstruction verified")
    # Plane case, frame components before imposing Einstein's equations.
    def plane(expr):
        return expr.subs({P:0,Q:0}).doit()
    aa = (1/(4*t*t)+(d(A,t)+lt)/(2*t))/N2
    bb = d(A,t)/(2*t*N2)
    jj = (d(A,x)+lx)*c/(2*t*N2)
    frame = [1/(c*e(A)),e(-A),1/sp.sqrt(t),1/sp.sqrt(t)]
    pairs = [(i,j) for i in I for j in I if i<j]
    target = sp.diag(r,aa,aa,bb,bb,k)
    target[1,3]=target[3,1]=target[2,4]=target[4,2]=jj
    kval = 0
    for p,(i,j) in enumerate(pairs):
        for q,(l,n) in enumerate(pairs):
            val = plane(g[i,i]*R(i,j,l,n))*frame[i]*frame[j]*frame[l]*frame[n]
            check(val-target[p,q])
            kval += 4*(-1)**((i==0)+(l==0))*target[p,q]**2
    check(kval-4*(r*r+k*k+2*aa**2+2*bb**2-4*jj**2))
    check(2*bb+k-plane(G[0,0])/N2)
    check(2*aa-k-b*plane(G[1,1]))
    check(2*jj-c*plane(G[0,1])/N2)
    check(r+aa-bb-plane(G[2,2])/t)
    check(plane(G[0,0]-G[1,1]).subs(c,1).doit())
    check((T0-T1).subs(c,1)-e(2*A)*M)
    print("All plane frame entries, Lorentzian K and unit-speed no-go verified")
    # Differentiate the two first-order constraints and the KG flux system.
    B,J,D = t*T0,t*u*w,t*c*c*T1
    sub = {d(c,t):-c*t*N2*M,d(A,t):B-1/(4*t),d(A,x):J-lx,
           d(f,t,2):d(f,t,2)-wave(f)-N2*mu**2*f}
    def reduce(v):
        return v.subs(sub,simultaneous=True).subs(sub,simultaneous=True)
    evolution = {key:val for key,val in sub.items() if key != d(A,x)}
    v = d(D,x)-d(J,t)+t*N2*M*(d(h,x)-J)
    check(v.subs(evolution,simultaneous=True).subs(evolution,simultaneous=True))
    check(reduce(d(D,x)-d(J,t)))
    check(reduce(d(B,t)+1/(4*t*t)-lt*d(A,t)-c*c*(d(J,x)+lx*J)
                 +N2*(W-k+M/2)))
    L = lambda v:d(v,t,2)-d(v,x,2)
    for V,dt,dx in [(H,B,J-lx),(h,D,J)]:
        # Use a generic log and substitute its jets, avoiding replacement of c inside B.
        v = sp.Function('v')(t,x)
        F = sp.Function('F')
        jets = {d(v,t,2):d(dt,t),d(v,x,2):d(dx,x),d(v,t):dt,d(v,x):dx}
        for test in (F(v),e(-2*v),e(-6*v)):
            check((L(test)-d(test,v)*(d(dt,t)-d(dx,x))-d(test,v,2)*(dt**2-dx**2)).xreplace(jets))
        check(reduce(d(V,t)-dt))
    check(reduce(d(h,x)-J))
    check(reduce(d(e(-2*h),t)+2*t*T1*e(-2*H)))
    check(reduce(d(c**-2,t)-2*B/c**2+2*t*T1))
    # Unit-speed massless reduction of the exponential identity.
    bare = {mu:0,c:1}
    zero = lambda v: reduce(v).subs(bare).doit()
    Z = 2*sp.sqrt(t)*W
    bigD = t*(u*u-w*w)
    check(zero(e(-2*H)*(-2*(d(B,t)-d(J,x))+4*(B**2-J**2))-Z/t-Z*bigD))
    # On-shell homogeneous jets at zero pressure with psi*u < 0.
    U,N = sp.symbols("U N",positive=True)
    homo = {c:N*e(-A),u:U,w:0,d(f,x,2):0,f:-U/(mu*N),d(c,x):0}
    at = lambda v: reduce(v).subs(homo,simultaneous=True)
    q = 3/(4*t)+t*U**2
    check(at(W))
    check(at(d(W,t))-U**2*(2*mu/N-q/N**2))
    check(at(d(B,t))+t**2*U**4+U**2/4)
    check(at(d(D,t))-t*N**2*U**2*(2*mu/N-q/N**2))
    # Exact virial identity used in the late-time estimate.
    virial = d(t*f*u,t)/2+t*(c*c*w*w-f*c*d(c*w,x)-lt*f*u)/2
    check(reduce(virial-D))
    freq2 = sp.Function("b")(t)
    osc = sp.Function("y")(t)
    zz = freq2**sp.Rational(1,4)*osc
    residual = 5*d(freq2,t)**2/(16*freq2**3)-d(freq2,t,2)/(4*freq2**2)
    check((d(d(zz,t)/sp.sqrt(freq2),t)/sp.sqrt(freq2)+(1+residual)*zz)
          .subs(d(osc,t,2),-freq2*osc))
    print("Homogeneous jet obstruction and nonlinear virial identity verified")
    print("Momentum propagation, orbit evolution, wave chain rules, reconstruction and massless limit verified")

if __name__ == "__main__":
    verify()
