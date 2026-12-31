"""Independent exact checks of the extended sampler, spherical source gauge and plane wave."""
import sympy as sp

n = 0


def equal(left, right=0):
    global n
    if sp.cancel(sp.expand(left-right)) != 0:
        raise ArithmeticError(str(sp.factor(left-right)))
    n += 1


def connection(metric, xs):
    d = len(xs)
    inv = metric.inv()

    def diff(a, b, j):
        return metric[a,b].diff(xs[j])

    gamma = {(k,i,j): sp.cancel(sum(inv[k,l]*(diff(l,j,i)+diff(l,i,j)-diff(i,j,l))
                                       for l in range(d))/2)
             for k in range(d) for i in range(d) for j in range(d)}
    ric = sp.zeros(d)
    for i in range(d):
        for j in range(d):
            ric[i,j] = sp.cancel(sum(
                gamma[k,i,j].diff(xs[k])-gamma[k,i,k].diff(xs[j])+
                sum(gamma[k,k,l]*gamma[l,i,j]-gamma[k,j,l]*gamma[l,i,k] for l in range(d))
                for k in range(d)))
    return gamma, ric


def source():
    x,v=sp.symbols("x v")
    f=sp.Function("F")(x,v)
    r=sp.Function("r")(x,v)
    b=sp.Matrix([[f,1],[1,0]])
    gamma,ric=connection(b,[x,v])
    for i in range(2):
        for j in range(2):
            equal(ric[i,j],b[i,j]*f.diff(v,2)/2)
    xs=[x,v]
    h=sp.Matrix(2,2,lambda i,j: r.diff(xs[i],xs[j])
                -sum(gamma[k,i,j]*r.diff(xs[k]) for k in range(2)))
    base=ric-2*h/r
    P,L=sp.Matrix([1,-f/2]),sp.Matrix([0,1])
    p,q=r.diff(x)-f*r.diff(v)/2,r.diff(v)
    def proj(a,c):
        return (a.T*base*c)[0]
    B=(1-2*p*q)/r**2
    omega=B-sp.trace(b.inv()*h)/r
    D=r*(B-omega)/2
    equal(B+proj(P,L)-omega, f.diff(v,2)/2)
    equal(p.diff(v), D)
    equal(q.diff(v), -r*proj(L,L)/2)
    equal(p.diff(x),-r*proj(P,P)/2+f*D/2-f.diff(v)*p/2)
    equal(q.diff(x),D-f*r*proj(L,L)/4+f.diff(v)*q/2)


def wave():
    u,v,x,y=sp.symbols("u v x y")
    a=sp.Function("a")(u)
    metric=sp.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,a*a,0],[0,0,0,a*a]])
    _,Ric=connection(metric,[u,v,x,y])
    for i in range(4):
        for j in range(4):
            equal(Ric[i,j], -2*a.diff(u,2)/a if i==j==0 else 0)
    equal(sp.trace(metric.inv()*Ric))
    E,g,N,ell=sp.symbols("epsilon g N L",positive=True)
    shift=ell*sp.sin(u/ell)/sp.sqrt(4*sp.pi*g*N)
    equal(8*sp.pi*g*N*shift.diff(u)**2,2*sp.cos(u/ell)**2)


def sampler():
    t,x,s,b,c=sp.symbols("t x s b c", positive=True)
    q=sp.Function("q")
    h=q(t+x/2)*q(t-x/2)
    Q=q(t)
    equal(2*h.diff(x,2).subs(x,0).doit(), Q*Q.diff(t,2)-Q.diff(t)**2)
    equal(8*h.diff(x,4).subs(x,0).doit(),
          Q*Q.diff(t,4)-4*Q.diff(t)*Q.diff(t,3)+3*Q.diff(t,2)**2)
    F=(1-s/b)*(1-c*s/b)
    E,M=sp.integrate(F.diff(s)**2,(s,0,b)),sp.integrate(F**2,(s,0,b))
    equal(E,(1+c**2/3)/b)
    equal(M,b*(sp.Rational(1,3)-c/6+c*c/30))
    der=sp.factor(((sp.Rational(3,2)-2*E)/M).subs(b,sp.Rational(8,3)).diff(c))
    equal(der,der.subs(c,0)*100*(5*c*c-26*c+15)/(15*(c*c-5*c+10)**2))
    H=sp.Function("H")(s)
    R=sp.Function("R")(s)
    A=H.diff(s)/H
    equal((R.diff(s)/H).diff(s)/H,(R.diff(s,2)-A*R.diff(s))/H**2)
    # The distant imaginary log cancels exactly, including its factor two.
    h0,hx,cut,unit=sp.symbols("h0 hx chi unit")
    equal((hx-h0*unit)-2*(1-cut)*hx/2,cut*(hx-h0)+h0*(cut-unit))
    # For 0<lambda<=1 and d>=lambda, d^3/lambda^2 is controlled
    # by d/lambda at d<=sqrt(lambda). Test all endpoint exponents.
    for a in (sp.Rational(1,2),1):
        for loss in (3*a-2-(a-1), -a-1+2, 2*a+a-1):
            if loss < 0:
                raise ArithmeticError("dyadic scaling")


if __name__ == "__main__":
    source()
    wave()
    sampler()
    print("PASS extended source, plane wave, sampler and scaling checks",n,"identities")

