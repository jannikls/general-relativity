"""Rational-function proof with no parameter specialization. All assertions exact."""
from sympy.polys.fields import field
from sympy import QQ
from time import monotonic
start=monotonic()
K,x,L,k,u,r,A,w,t=field('x,L,k,u,r,A,w,t',QQ)
o=K.zero; e=K.one; C=3*e/2
def check(label,*values):
    for y in values:
        if not (y==0):
            raise AssertionError((label,str(y)[:700]))
    print(label, len(values),'zero residuals',round(monotonic()-start,3),flush=True)
def n(b):
    # b = Q² mathcal B
    Y=L*L-b
    return (L-C)**2*(Y-C*C+2*x)**2-b*(Y**2-(2*C*C-(1-2*x)**2)*Y-(1-2*x)*(3-2*x)*L+117*e/16-3*x-3*x*x)
s=1-u*u
def mat(z):
    a=C-L+x*z*u; b=C+L+x*z*u
    c=z*(1+x)/2
    return ((c,a/x),(b/s,4*u/s-c))
def step(row,M,var,add=o):
    p,q=row
    return (p.diff(var)+(M[0][0]+add)*p+M[1][0]*q,
            q.diff(var)+M[0][1]*p+(M[1][1]+add)*q)
def angular(z):
    M=mat(z); R=mat(-z)
    v=(s,o)
    for _ in range(3): v=step(v,M,u,z*(1-x)/2)
    v=tuple(x*x*i for i in v)
    p=tuple((d-R[1][1]*f)/R[1][0] for d,f in zip(step(v,M,u),v))
    for f in (*p,*v):
        if not (f.denom==1 or f.denom.is_ground):
            raise AssertionError('f.denom==1 or f.denom.is_ground')
    T=(p,v)
    for i in (0,1):
        check('angular map row '+str(i),*[d-R[i][0]*p[j]-R[i][1]*v[j] for j,d in enumerate(step(T[i],M,u))])
    return T
T=angular(k); U=angular(-k)
NN=n(x*x*k*k)
check('opposite composition',*[U[i][0]*T[0][j]+U[i][1]*T[1][j]-(NN if i==j else o) for i in (0,1) for j in (0,1)])
F=(L-C)*(L*L-C*C+2*x)+k*k*x*x*(5*e/2-2*x-L)
g=L*L-x*x*k*k+(1-2*x)*L+3*x-15*e/4
G=x*k*g
check('pole elimination',NN-(F-G)*(F+G),F+(5*e/2-2*x-L)*g-2*(2*L-3)*(x-1)**2)
for sign in [1,-1]:
    check('regular pole '+str(sign), T[0][0].subs(u,sign)-F-sign*G,T[0][1].subs(u,sign))
print('first order angular matrix Q^3 S on (p,Qq)')
for row in T:
    for elem in row: print(elem)
# Radial scalar equation after conjugating w_epsilon, using w=i*omega, A=a².
# v=i Delta w_sharp/(Q times gauge); g=w_epsilon/gauge.
D=r*r-2*r+A+x; beta=2*x/(1-x); P=w*(2*(r*r+A)+beta*D)
def radial(ep):
    a=C+ep*(L+beta*w*(r-x)); b=C+ep*(-L+beta*w*(r-x))
    d=(1+3*ep)*e/2
    H=P+d*D.diff(r)
    M=((-H/D,a/D),(-b/x,beta*w))
    f=a*D
    g=a*(D.diff(r)+H-beta*w*D)-a.diff(r)*D
    h=a*(H.diff(r)-beta*w*H+a*b/x)-a.diff(r)*H
    return M,(f,g,h),a
M,(f,g,h),_=radial(-1)
R,_,ap=radial(1)
v=(e,o)
for j in range(3): v=step(v,M,r)
p=tuple((d-R[0][0]*c)/R[0][1] for d,c in zip(step(v,M,r),v))
check('radial cubic intertwining row 2',*[d-R[1][0]*v[j]-R[1][1]*p[j] for j,d in enumerate(step(p,M,r))])
# outgoing Laurent g=r²+c1 r+c2+c3/r+...
def cf(poly,i):
    if not (poly.denom.degree(r.to_poly())<=0):
        raise AssertionError('poly.denom.degree(r.to_poly())<=0')
    return K(poly.numer.coeff_wrt(r.to_poly(),i))/K(poly.denom)
def power(j,p):
    d=2-j
    return d*(d-1)*cf(f,p-d+2)+d*cf(g,p-d+1)+cf(h,p-d)
print('radial polynomial degrees',*[y.numer.degree(r.to_poly()) for y in (f,g,h)])
if not (f.numer.degree(r.to_poly())<=3 and g.numer.degree(r.to_poly())<=3 and h.numer.degree(r.to_poly())<=2):
    raise AssertionError('f.numer.degree(r.to_poly())<=3 and g.numer.degree(r.to_poly())<=3 and h.numer.degree(r.to_poly())<=2')
check('indicial',power(0,4))
cs=[e]
for i in [1,2,3]:
    pivot=power(i,4-i)
    if not (pivot):
        raise AssertionError('pivot')
    print('outgoing pivot',i,pivot)
    cs.append(-sum(power(j,4-i)*cs[j] for j in range(i))/pivot)
cc=-2*x*w*w+n(-A*beta*beta*w*w)/(8*x**3)
check('outgoing constant',-6*w**3*cs[3]-cc)
# Fourier transform, variable t, y=t+2, d_r maps to -w y. G=exp(w t)*t^(2w)*U.
y=t+2; b=y+beta
def dt(row):
    return [v.diff(t)+w*y/t*v+(row[i-1] if i else o) for i,v in enumerate(row)]
def scale(a,row): return [v*a for v in row]
def add(*rows): return [sum(col) for col in zip(*rows)]
def rr(row): return scale(1/w,dt(row))
def delta(row): return add(rr(rr(row)),scale(-2,rr(row)),scale(A+x,row))
def fourier(ep):
    row=[e,o,o]; d=(1+3*ep)*e/2
    v=scale(1/(x*w*b),add(scale(C-ep*L-ep*beta*w*x,row),scale(ep*beta*w,rr(row))))
    res=add(delta(scale(-w*y,row)),scale(w*beta,delta(row)),
        scale(2*w,add(rr(rr(row)),scale(A,row))),scale(2*d,add(rr(row),scale(-1,row))),
        scale(-C-ep*L+ep*beta*w*x,v),scale(-ep*beta*w,rr(v)))
    expected=[-w*w*b*(y**3-x*t*y*y-A*t*b*(t-beta))+(C*C-L*L)/x*t*b+2*(L-ep*C)/(1-x)*t,
              t*(y*b+(1-3*ep)*t*b-t*y),t*t*y*b]
    check('Fourier conjugation '+str(ep),*[a*expected[2]-c*res[2] for a,c in zip(res,expected)])
    return expected
minus=fourier(-1); plus=fourier(1)
check('x cubic map',plus[2]-minus[2],plus[1]+6*plus[2]/y-minus[1],plus[0]+3*plus[1]/y+6*plus[2]/y**2-minus[0])
print('all exact checks passed')
