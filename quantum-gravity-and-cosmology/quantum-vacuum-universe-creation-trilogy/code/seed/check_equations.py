#!/usr/bin/env python3
"""Independent exact differential and algebra checks for the three tests and the seed."""
from sympy import (Function, Matrix, Rational as R, cosh, diff, exp, factor,
                   integrate, log, simplify, sin, sqrt, symbols, tanh, trigsimp)

count = 0


def equal(left, right, name):
    global count
    error = factor(left-right)
    if error != 0:
        error = simplify(error)
    if error != 0:
        raise ArithmeticError(f"{name} has residual {error}")
    count += 1


def require(test, name):
    if not test:
        raise ValueError(name)


def metric_tools(coords, g, inverse):
    rng = range(len(coords))
    gamma = [[[sum(inverse[i,k]*(diff(g[a,k],coords[b])+diff(g[b,k],coords[a])
                              -diff(g[a,b],coords[k])) for k in rng)/2
               for b in rng] for a in rng] for i in rng]
    def hess(u,a,b):
        return diff(u,coords[a],coords[b])-sum(gamma[i][a][b]*diff(u,coords[i]) for i in rng)

    def ric(a,b):
        return sum(diff(gamma[k][a][b],coords[k])-diff(gamma[k][a][k],coords[b])
                   +sum(gamma[k][k][i]*gamma[i][a][b]-gamma[k][b][i]*gamma[i][a][k]
                        for i in rng) for k in rng)

    def trace(func):
        return sum(inverse[a,b]*func(a,b) for a in rng for b in rng if inverse[a,b]!=0)

    return hess, ric, trace


def dilation():
    r,t = symbols("r t", positive=True)
    A = Function("A")(r-t)
    u = A/r
    TT = (diff(u,t)**2+diff(u,r)**2)/2-diff(r**2*diff(u*u,r),r)/(6*r**2)
    P = diff(A,r)**2-diff(A*A,r,2)/6
    equal(TT-P/r**2, -A*diff(A,r)/(3*r**3)+A**2/(6*r**4), "flat subtraction")
    # Compact polynomial control on (1,2), f=(r-1)^16(2-r)^16 with finite jet extension.
    from math import factorial
    def flux(a):
        return sum(R(factorial(i+32)*factorial(32),factorial(i+65))*k
                   for i,k in enumerate([1,2,1]))/(2*a**3)
    f = (r-1)**16*(2-r)**16
    equal(integrate(r**2*f**2,(r,1,2))/2,flux(1),"flat nonzero dilation")
    require(flux(1) > flux(2) > 0,"dilation negative control")
    print("PASS test 1, flat improved stress, nonzero dilation and integrable residual")


def optical():
    v = symbols("Q")
    q = Function("q")(v)
    z = symbols("z")
    A = Function("A")
    P = lambda u,x: diff(u,x)**2-diff(u*u,x,2)/6
    equal(P(A(q),v)-P(A(z),z).subs(z,q)*diff(q,v)**2,
          -diff(A(z)**2,z).subs(z,q)*diff(q,v,2)/6,"connection defect")
    t,r,h,th,az = symbols("t r h theta az", positive=True)
    coords = [t,r,th,az]
    f=1-h/r
    g=Matrix.diag(-f,1/f,r*r,r*r*sin(th)**2)
    hess,ric,trace = metric_tools(coords,g,Matrix.diag(-1/f,f,r**-2,1/(r*sin(th))**2))
    Q=r+h*log(r-h)-t
    equal(diff(Q,r)*f,1,"optical")
    equal(diff(Q,h,2),-2/(r-h)-h/(r-h)**2,"second delay variation")
    for a,b in [(0,0),(0,1),(1,1),(2,2)]:
        equal(trigsimp(ric(a,b)),0,"vacuum row")
    u=A(Q)/r
    scalar = trace(lambda i,j: hess(u*u,i,j))
    equal(trace(lambda i,j: hess(u,i,j)),-diff(f,r)*A(Q)/r**2,"potential")
    du2 = trace(lambda i,j: diff(u,coords[i])*diff(u,coords[j]))
    c = -R(1,3)+h/(2*r)
    for (a,b),c3,c4 in zip([(0,0),(0,1),(1,1),(2,2)],[1,-1/f,1/f**2,0],
                           [f,0,-1/f,1-3*h/r]):
        T = (diff(u,coords[a])*diff(u,coords[b])-g[a,b]*du2/2
             +(g[a,b]*scalar-hess(u*u,a,b))/6)
        radiation = P(A(z),z).subs(z,Q)*diff(Q,coords[a])*diff(Q,coords[b])/r**2
        equal((T-radiation)/(r**2 if a==2 else 1),
              c*c3*A(Q)*diff(A(z),z).subs(z,Q)/r**3+c4*A(Q)**2/(6*r**4),
              f"tensor remainder {a},{b}")
    # Algebraic branch of the exact coupled test, with q=-s.
    y,m,ep = symbols("y m ep",positive=True)
    mprime = y**2/4
    equal(2*m/ep**2-2*mprime/ep+y**2/(2*ep), 2*m/ep**2,"edge cancellation")
    require(0 < R(288,1000)*2/9/3**9 - R(181,2**40), "edge sign by 2<exp(1)<3")
    require(R(6*1203,40)<181,"tail error")
    print("PASS test 2, optical chain, Schwarzschild potential and tensor, coupled edge sign")


def response():
    s,r,th,az = symbols("s r theta az", positive=True)
    b,g,psi=[Function(k)(s,r) for k in ("b","g","psi")]
    met = Matrix([[-g*b,-g,0,0],[-g,0,0,0],[0,0,r*r,0],[0,0,0,r*r*sin(th)**2]])
    inv = Matrix([[0,-1/g,0,0],[-1/g,b/g,0,0],[0,0,1/r**2,0],[0,0,0,1/(r*sin(th))**2]])
    hess,ric,trace = metric_tools([s,r,th,az], met, inv)
    m=r*(1-b/g)/2
    equal(ric(1,1),2*diff(g,r)/(r*g),"rr equation")
    equal(trigsimp(ric(2,2)),1-diff(r*b,r)/g,"angular equation")
    equal(ric(0,0)-b*ric(0,1),-2*g*diff(m,s)/r**2,"time transport")
    H=diff(r*psi,r)
    X=H-psi
    L=lambda y: diff(y,s)-b*diff(y,r)/2
    equal(r*g*trace(lambda i,j:hess(psi,i,j)),-2*L(H)+diff(b,r)*X,"incoming wave")
    equal(diff(m,r).subs({diff(g,r):g*X**2/(2*r),diff(b,r):(g-b)/r}),b*X**2/(4*g),"radial mass")
    amplitude,V,z=symbols("amplitude V z")
    equal(diff(m,r).subs({diff(g,r):g*(X**2/r+r*amplitude**2*z**2)/2,
                          diff(b,r):(g*(1-r**2*V)-b)/r}),
          b*(X**2+r**2*amplitude**2*z**2)/(4*g)+r**2*V/2,"massive radial mass")
    equal(-r*r*diff(psi,s)*(diff(psi,s)-b*diff(psi,r))/(2*g)-b*b*X**2/(8*g),
          -r*r*L(psi)**2/(2*g),"incoming mass")
    equal(diff(L(H)-diff(b,r)*X/2,r),
          L(diff(H,r))-diff(b,r)*diff(H,r)-(diff(b,r,2)-diff(b,r)/r)*X/2,"incoming derivative")
    a=symbols("a",positive=True)
    equal(diff(r**3/(3*a*(a+r)**3),r),r**2/(a+r)**4,"transport majorant")
    # Target metric W=F/C^2 on a curve in field space.
    phi,w=[Function(k)(s) for k in ("phi","w")]
    C=cosh(w/sqrt(6))
    F=exp(sqrt(R(2,3))*phi)
    W=F/C**2
    u=sqrt(6)*exp(phi/sqrt(6))*tanh(w/sqrt(6))
    equal((R(3,2)*(diff(W,s)/W)**2+diff(u,s)**2/W).rewrite(exp),
          (diff(w,s)**2+C**2*diff(phi,s)**2).rewrite(exp),"field metric")
    print("PASS test 3, incoming equation, constraint and mass transport, field metric")


def seed():
    r,f,h,t,p,d,V = symbols("r f h s p d V",positive=True)
    density=(p*p+d*d)/2+V
    E=density-h*p*d/t
    equal(E, V+(p-h*d/t)**2/2+(t*t-h*h)*(d/t)**2/2, "seed square")
    equal(-(1-t*t+h*h-r*r*E)*t/(2*h*r),
          -r*p*d/2+t*(r*density-(1-t*t+h*h)/r)/(2*h),"collar")
    w=symbols("w")
    F=1+4*p-2*w
    Fn=4*(-2*w)-2*(R(1,2)-3*w-w*w/(2*p))
    equal(F*p,(F-1)**2/4-p*Fn,"Jordan evolution")
    H2=p/(1+4*p)*(1-1/(2*(1+4*p)))**2
    equal(3*H2, R(3,4)*p/(1+4*p)**3+R(3,4)*(1-1/(1+4*p))**2,"launch constraint")
    sigma=symbols("sigma")
    equal((1-sigma/2)**2*(1-sigma/5)-(1+sigma/400)*(1-sigma)**2,
          sigma*(319-218*sigma-21*sigma**2)/400,"extreme distance")
    equal(R(9,4)*R(147,256)-1,R(299,1024),"wall")
    # Double-null chart through a marginal sphere, no division by a null derivative.
    u,v=symbols("u v")
    x,l,y=[Function(n)(u,v) for n in ("x","l","y")]
    cross=-diff(x,u)*diff(x,v)/x-exp(2*l)*(1-x*x*V)/(4*x)
    mixed=-diff(y,u)*diff(y,v)/2+diff(x,u)*diff(x,v)/x**2+exp(2*l)/(4*x**2)
    equal(1+4*exp(-2*l)*(diff(x,u)*diff(x,v)+x*cross),x**2*V,"angular gluing")
    equal(-2*mixed-2*cross/x,diff(y,u)*diff(y,v)-exp(2*l)*V/2,"cross gluing")
    print("PASS seed constraints, collar and protected launch checks")


if __name__ == "__main__":
    dilation()
    optical()
    response()
    seed()
    print(f"PASS {count} exact symbolic identities")
