"""A small exact certificate for the finite projections in the Kundt proof."""
import sympy as s
x,y,a,b=s.symbols('x y a b')
B=3*x+y-4
J=2+x-a*(2+y)
h=(1-a)*J/B
z=2*a-3-3*(2*x-y)*(1-a)/B
d=[x*(1-y), y*(3*b-2-y), 1+x-a*(1+y)]
D=[x*(3*a-2-x), y*(1-x), a*a+h-a]
def act(f,v):return sum(di*s.diff(f,k) for k,di in zip([x,y,a],v))
def num(f):return s.cancel(f).as_numer_denom()[0]
F=num(act(h,d)-J+2*(1+y)*h)
G=num(act(z,d)-5-11*x+(1+y)*z)
det=s.diff(F,b)*G-s.diff(G,b)*F
Q=s.cancel(-det/(9*y*(a-1)*B))
assert Q.is_polynomial(a,x,y) and s.degree(Q,a)==2
print('Q',s.expand(Q))
W=s.resultant(Q,num(act(Q,D)),a)
H=s.cancel(W/((x-1)*(y-1)))
assert H.is_polynomial(x,y)
Z0=(x**2-3*x*y-2*x+4)/(2*(x-1)*(y+2))
Z1=(13*x**2-19*x*y-16*x+10*y+12)/((y+2)*(5*x+y-6))
def tail(z):
    return num((act(z,d)-5-11*x+(1+y)*z).subs(b,(2+y)/(2+x)))
for label,f in [('general',H),('zero',tail(Z0)),('nonzero',tail(Z1))]:
    g=f.xreplace({x:y,y:x})
    dx,dy=s.degree(f,x),s.degree(g,x)
    print(label,'bidegree',dx,dy)
    if label!='general':print('numerator',s.factor(f))
    for k in range(2,20):
        u,v=[s.Poly(j.subs(y,k),x,modulus=101) for j in (f,g)]
        if (u.degree(),v.degree())!=(dx,dy) or u.gcd(v).degree()!=0:continue
        print('mod 101, y =',k,'leading residues',int(u.LC())%101,int(v.LC())%101)
        print('coefficients',*[list(map(lambda c:int(c)%101,j.all_coeffs())) for j in (u,v)])
        degrees=[]
        while not v.is_zero:
            degrees.append(v.degree())
            u,v=v,u.rem(v)
        assert u.degree()==0
        print('divisor degrees',degrees,'terminal residue',int(u.LC())%101)
        break
    else: raise RuntimeError(label)
print('Finite projection checks PASS')
