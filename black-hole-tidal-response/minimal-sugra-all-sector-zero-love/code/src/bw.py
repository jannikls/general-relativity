"""Smoothness, asymptotics and rotation. Coordinate distances measured on GH R^3."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
import sympy as S
t,x,y,X,Y,T,e=S.symbols('t x y X Y T e')
Q=S.Rational
def vec(*v):return S.Matrix(v)
def pair(a,b):return a.dot(vec(b[3],3*b[2]/2,-3*b[1]/2,-b[0]))
def I(H):
    v,k,l,m=H
    return v*l**3+Q(3,4)*l*l*k*k-2*m*k**3-3*v*k*l*m-v*v*m*m
def warp(H):
    v,k,l,m=H
    return v*l+k*k,m*v*v+Q(3,2)*k*v*l+k**3
v,k,l,m=S.symbols('v k l m')
A,B=warp(vec(v,k,l,m))
assert S.expand(A**3-B**2-v*v*I(vec(v,k,l,m)))==0
h=vec(1,t,Q(1,3),-t/2-t**3)
g=vec(1,1,-1,Q(1,2)); f=vec(-1,1,1,Q(1,2))
d=S.factor(pair(g,f)/pair(h,g))
assert pair(h,g+f).expand()==0
print('pair_12',pair(g,f),'h1',pair(h,g),'d',d,'Iinf',S.factor(I(h)))
mass=lambda a:S.factor(S.diff(I(h+e*a),e).subs(e,0)/(4*I(h)))
m1,m2,M=map(mass,[g,f,g+f])
print('mass weights',m1,m2,'M',M,'d/M',S.factor(d/M))
print('t=2 weights',m1.subs(t,2),m2.subs(t,2),'COM/midpoint quadrupole',S.factor(4*m1*m2/M**2).subs(t,2))
assert mass(h)==1 and S.cancel(d/M-4*(3*t*t+1)/(9*t*t*(t*t-1)))==0
for u,o in [(g,f),(f,g)]:
    # centre expansion for any finite amplitude satisfying the bubble equation
    a=S.Symbol('a')
    H=u/e+o/a+h*d/a
    Z,mu=warp(H)
    assert S.limit(mu/H[0]**2,e,0)==0
    print('centre',u[0],'Z at finite separation a',S.factor(S.limit(Z/H[0],e,0)))
H=h+2/d*(g/(x-y)+f/(x+y))
Z=S.factor(warp(H)[0])
print('ZV',Z)
w=pair(g,f)*(1-y*y)*(x-1)/(x*x-y*y)
for j,rhs in [(y,d/2*(x*x-1)*pair(H,H.diff(x))),(x,-d/2*(1-y*y)*pair(H,H.diff(y)))]:
    print('rotation multiplier',S.factor(rhs/w.diff(j)))
c=S.factor(-d/2*(1-y*y)*pair(H,H.diff(y))/w.diff(x))
w=w*c
assert S.cancel(w.diff(y)-d/2*(x*x-1)*pair(H,H.diff(x)))==0
print('omega',w)
def check(z):
    num,den=S.fraction(S.factor(z))
    for poly in [num,den]:
        # both patches y=+/-U/(1+U), x=1+X,t=1+T
        for sign in [1,-1]:
            n=max(0,S.degree(poly,y))
            pol=S.Poly(poly.subs({x:1+X,t:1+T}),X,T,y)
            terms={}
            for (i,j,k),a in pol.terms():
                for h0 in range(n-k+1):
                    idx=(i,j,k+h0)
                    terms[idx]=terms.get(idx,0)+a*sign**k*S.binomial(n-k,h0)
            assert min(terms.values())>=0 and any(i==k==0 and a>0 for (i,j,k),a in terms.items())
            print('positive patch',sign,'terms',sum(u>0 for u in map(int,terms.values())),'positive T terms',[(j,a) for (i,j,k),a in terms.items() if i==k==0 and a>0])
check(Z)
rho2=d*d/4*(x*x-1)*(1-y*y)
check(S.cancel((rho2*I(H)-w*w)/((x-1)*(1-y*y))))
