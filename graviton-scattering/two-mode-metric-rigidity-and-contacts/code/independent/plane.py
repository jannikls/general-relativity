"""Brinkmann covariant Palatini variation, co-rotating and exact modes.
Also independent coefficient, jet and receipt checks."""
import sympy as s
import itertools as it, math,re
from pathlib import Path
from functools import cache
from decimal import Decimal as D,getcontext
getcontext().prec=140
u,v,x,y=s.symbols('u v x y',real=True);coords=[u,v,x,y];I=s.I
A,B=[s.Function(z)(u) for z in 'AB']
t=[2,3];d=range(4)
K=s.Matrix([[A,B],[B,-A]])
xy=s.Matrix([x,y]);H=(xy.T*K*xy)[0]
g=s.Matrix([[H,1,0,0],[1,0,0,0],[0,0,1,0],[0,0,0,1]])
gi=g.inv()
def check(*args):
    for w in args:
        for a in list(w) if isinstance(w,s.MatrixBase) else [w]:
            assert s.expand(a)==0,a
def der(i,f):return s.diff(f,coords[i])
def box(a):return 2*der(0,der(1,a))-H*der(1,der(1,a))+der(2,der(2,a))+der(3,der(3,a))
@cache
def G(i,j,k):
    if i==1 and j*k==0:return der(j+k,H)/2
    if i in t and j+k==0:return -der(i,H)/2
    return s.S.Zero
for i,j,k in it.product(d,repeat=3):
    check(der(i,g[j,k])-sum(G(z,i,j)*g[z,k]+G(z,i,k)*g[j,z] for z in d))
@cache
def R(i,j,k,l):
    return sum(g[i,a]*(der(k,G(a,l,j))-der(l,G(a,k,j))+sum(G(a,k,b)*G(b,l,j)-G(a,l,b)*G(b,k,j) for b in d)) for a in d)
for i,j in it.product(d,repeat=2):
    check(sum(gi[a,b]*R(a,i,b,j) for a,b in it.product(d,repeat=2)))
    if i in t and j in t:check(R(0,i,0,j)+K[i-2,j-2])
idx=list(it.combinations_with_replacement((0,2,3),2))
h=s.zeros(4)
for i,j in idx:h[i,j]=h[j,i]=s.Function('a%d%d'%(i,j))(*coords)
@cache
def dh(i,j,k):return der(i,h[j,k])-sum(G(z,i,j)*h[z,k]+G(z,i,k)*h[j,z] for z in d)
@cache
def L(i,j,k):return s.expand(sum(gi[i,z]*(dh(j,k,z)+dh(k,j,z)-dh(z,j,k)) for z in d)/2)
@cache
def nab(i,j,k,l):
    return der(i,L(j,k,l))+sum(G(j,i,z)*L(z,k,l)-G(z,i,k)*L(j,z,l)-G(z,i,l)*L(j,k,z) for z in d)
ric=s.Matrix(4,4,lambda i,j:sum(nab(z,z,i,j)-nab(j,z,i,z) for z in d))
sc=(gi*ric).trace();T=(gi*h).trace()
Z={i:der(1,h[0,i])+sum(der(z,h[z,i]) for z in t) for i in t}
W=der(1,der(1,h[0,0]))+sum(der(i,der(1,h[0,i])+Z[i]) for i in t)
check(2*ric[1,1]+der(1,der(1,T)),sc-W+box(T))
for i,j in it.product(t,repeat=2):
    check(2*ric[1,i]-der(1,Z[i]-der(i,T)),2*ric[i,j]+box(h[i,j])-der(i,Z[j])-der(j,Z[i])+der(i,der(j,T)))
    check(nab(1,0,j,i)-nab(j,0,1,i)+der(1,der(1,h[i,j]))/2)
print('Palatini, vanishing background Ricci, all constraints, transverse wave operator OK')
# Direct dual on the first index pair and the four copies from antisymmetry.
dual=s.Matrix(2,2,lambda i,j:sum(s.LeviCivita(0,i+2,1,l)*R(0,l,0,j+2) for l in t))
vp=(h[2,2]-h[3,3])/2;vx=h[2,3]
hh=h[2:,2:].diff(v,2)
check(4*(K*hh).trace()-8*(A*vp+B*vx).diff(v,2),-4*(dual*hh).trace()-8*(A*vx-B*vp).diff(v,2))
# Flat Hessian from the retained Palatini Einstein rows.
pu,k,px,py=s.symbols('p_u k p_x p_y')
p=s.Matrix([pu,k,px,py]);eq=gi*(ric-g*sc/2)*gi
modes=s.symbols('a:6')
pw=s.exp(I*sum(a*b for a,b in zip(coords,p)))
rules={h[i,j]:z*pw for (i,j),z in zip(idx,modes)}
rules.update({A:0,B:0})
algebra=s.Matrix([s.expand(eq[i,j].xreplace(rules).doit()/pw) for i,j in idx])
mat=algebra.jacobian(modes)
det=s.factor(mat.det(method='berkowitz'))
ghost=(k*s.eye(4)+p*s.Matrix([[0,1,0,0]])).det()
check(det+k**8*(2*pu*k+px**2+py**2)**2/32,ghost-2*k**4)
print('full flat determinant, gauge',det,ghost)
b=s.Matrix([s.Function('f')(u),s.Function('g')(u)])
def act(f):return b.dot(s.Matrix([der(i,f) for i in t]))-b.diff(u).dot(xy)*der(1,f)
check((box(act(vx))-act(box(vx))).subs(dict(zip(b.diff(u,2),K*b))))
for i in t:check(act(Z[i])-der(1,act(h[0,i])+sum(b[j-2].diff(u)*h[j,i] for j in t))-sum(der(j,act(h[j,i])) for j in t))
check(act(W)-der(1,der(1,act(h[0,0])+2*sum(b[j-2].diff(u)*h[0,j] for j in t)))-sum(der(i,der(1,act(h[0,i])+sum(b[j-2].diff(u)*h[j,i] for j in t))+act(Z[i])) for i in t))
print('Heisenberg commutant inputs, dual signs and Z,W transformation OK')
a,b,c,X,z,Y,alpha=s.symbols('a b c X z Y alpha',real=True)
P=s.Matrix([vp,vx]);J=s.Matrix([[0,-1],[1,0]])
O=s.eye(2)*s.cos(alpha*u)+J*s.sin(alpha*u)
check((O.T*(O*P).applyfunc(box)-P.applyfunc(box)-2*alpha*J*P.diff(v)).applyfunc(s.trigsimp))
l,r=s.symbols('l r')
mass=s.hessian(a*(8*l)**2+b*64*l*r+c*(8*r)**2,(l,r))
G0=X*s.eye(2)+2*I*z*J
d8=(G0+Y*mass/128).det()
check(d8-X**2+4*z**2-Y*X*(a+c)-Y**2*(a*c-b*b/4))
D10=(G0+Y*X*mass/128).det()
for sign in (-1,1):
    check(D10.diff(Y).subs({Y:0,X:sign*2*z})-4*z*z*(a+c))
    check((mass.subs({b:sign*2*I*a,c:-a}))**2)
check((4*a*c-b*b).subs(c,-a)+(b-2*I*a)*(b+2*I*a))
print('mass',mass,'D8',d8,'D10',D10,'trace-free discriminant',s.factor(4*a*(-a)-b*b))
k,E,mu,t0,q,s0=s.symbols('k E mu t0 q s',real=True)
phase=I*k*v-I*E*u-c*k*(y*y+I*x*x)/2
# logarithmic derivatives
grad=[phase.diff(v0) for v0 in coords]
eig=sum(gi[i,j]*(grad[i].diff(coords[j])+grad[i]*grad[j]) for i,j in it.product(d,repeat=2))
check(eig.subs({A:c*c,B:0})+mu*k**4-k*(2*E-c*(1+I)+mu*k**3))
kk=s0-I*t0;EE=(c*(1+I)-mu*kk**3)/2
Q=s.expand_complex(2*(kk-EE))
check(s.im(Q)-mu*(t0**3-3*s0**2*t0)+2*t0+c,s.re(Q)-mu*(s0**3-3*s0*t0**2)-2*s0+c)
check(s.im(-(kk+EE)/s.sqrt(2))-s.sqrt(2)*t0-s.im(Q)/(2*s.sqrt(2)))
q3=s.expand(s.re(Q).subs(s0,t0/s.sqrt(3))).coeff(t0,3)/(2*s.sqrt(2))
check(q3+4*mu/(3*s.sqrt(6)),q3**2*27-8*mu**2)
print('exact complex dispersion, real q, growth and leading q/Y^3',q3)
# Jet contraction in the monomial coefficient basis rather than point samples.
ij=list(it.combinations_with_replacement(range(5),2))
def entry(k,pair,degree):
    return sum(math.comb(2,i-k)*math.comb(4,j) for i,j in set(it.permutations(pair)) if k<=i<=k+2 and i+j==degree+k)
M=s.Matrix([[entry(k,ij0,l) for ij0 in ij] for k in range(3) for l in range(7)])
assert M.rank()==14
print('jet nullspace',list(M.nullspace()[0]))
def ratio(a,b):return s.cancel(((a-b)/s.conjugate(a-b))**4)
delt=s.expand_complex(ratio(0,1)*ratio(2+I,3-I)-ratio(0,2+I)*ratio(1,3-I))
assert s.simplify(delt+(1152+336*I)/625)==0
print('phase',delt)
# Cubic trace in a real Lorentz bivector frame (electric, magnetic).
def tf(prefix):
    a,b,c,d,e=s.symbols(prefix+'0:5')
    return s.Matrix([[a,b,c],[b,d,e],[c,e,-a-d]])
E,M=tf('e'),tf('b')
W=E.row_join(M).col_join((-M).row_join(E))
O=s.zeros(3);eye=s.eye(3);star=O.row_join(eye).col_join((-eye).row_join(O))
S=tf('s')+s.eye(3)*s.Symbol('d')
a,b,c=s.symbols('a b c');N=s.Matrix([[0,a,b],[-a,0,c],[-b,-c,0]])
F=S.row_join(N).col_join(N.row_join(-S))
R=s.Symbol('R');C=W+F+s.eye(6)*R/12
check(((star*C)**3+star*W**3-3*star*W*F**2+R*star*W**2/4).trace())
print('real Lorentz 20-coordinate oriented trace identity OK')
# Validate every printed numerical enclosure, including last digits.
def ball(field,z):
    s0=field.strip('[]')
    if '+/-' not in s0: assert D(s0)==z,(s0,z)
    else:
        mid,rad=map(D,s0.split('+/-'))
        assert abs(z-mid)<=rad,(s0,z)
for host in ('A','B','C'):
    lines=Path('logs/arb-'+host+'.txt').read_text().splitlines();cnt=0
    for line in lines:
        if line.startswith('mu='):
            sign,y0,X,Q,G,T=re.fullmatch(r'mu=(.*?) Y=(.*?) Re k=(.*?) q=(.*?) growth=(.*?) growth\^3/\|q\|=(.*)',line).groups()
            y0,sign=map(D,(y0,sign));c=D('0.1')
            x0=((y0*y0-(2+c/y0)/sign)/3).sqrt()
            q0=((sign*(x0**3-3*x0*y0**2)+2*x0-c)/(2*D(2).sqrt()))
            g=D(2).sqrt()*y0
            for field,z0 in zip([X,Q,G,T],[x0,q0,g,g**3/abs(q0)]):ball(field,z0);cnt+=1
        if line.startswith('Taub r='):
            r,n,den,e,o=re.fullmatch('Taub r=(.*?) n=(.*?)/(.*?) even=(.*?) odd=(.*)',line).groups()
            r=D(r);n=D(n)/D(den);rho=n*n+r*r
            ball(e,9*n*(r*r-n*n)/rho**3);ball(o,-9*(r**4-6*r*r*n*n+n**4)/(4*r*rho**3));cnt+=2
        if line.startswith('11x11'):
            ball(line.split(': ')[1].split(' encloses')[0],D(Path('logs/minor.txt').read_text().split()[0]));cnt+=1
    assert cnt==82
    print(host,cnt,'printed fields checked at 140 decimal digits')
print('PASS')
