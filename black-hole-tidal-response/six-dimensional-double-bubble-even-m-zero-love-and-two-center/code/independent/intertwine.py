"""Contract the same curvature operators with the proposed first-order maps. Verify divisibility in jet space."""
if not __debug__: raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import curvature as cv
from field4 import *
import json
cv.t,cv.s,L,m=variables('t','s','L','m')
cv.D=cv.t-cv.s
t,s,a,M=[x.a for x in (cv.t,cv.s,L,m)]
d=t-s
o=d**0
ends=(a,0*o,-o)
T=t*(t-a)*(t+1);S=s*(s-a)*(s+1)
def jet(c,u=0,v=0):return {(0,0):o*c,(1,0):o*u,(0,1):o*v}
def deriv(f,k):
    g={}
    for (i,j),c in f.items():
        g[i,j]=g.get((i,j),0)+c.derivative(k)
        key=i+(k==0),j+(k==1)
        g[key]=g.get(key,0)+c
    return g
def compose(eq,fields):
    r={}
    for (idx,i,j),w in eq.items():
        f=fields[idx]
        for k in [0]*i+[1]*j:f=deriv(f,k)
        for key,z in f.items():r[key]=r.get(key,0)+z*w
    return r
def sub(r,e,key):
    z=r.get(key,0)
    if z:return {k:r.get(k,0)*e[key]-e.get(k,0)*z for k in r.keys()|e.keys()}
    return r
def rods(f):
    for i,x,y,w in [(0,a,s,2),(1,t,-o,4)]:
        for k,z in f[i].items():
            assert not (z-w*f[6][k]-(6-w)*f[7][k]).compose(x,y,a,M)
ops=list(cv.system((L,R(0),R(-1)),m,0))
for i in range(3):
    x,y,z=ends[-i:]+ends[:-i]
    b=(t-x)*(t-z); c=(s-x)*(s-z)
    # Drift of the conjugate scalar on jets.
    E=jet((4-M**2/4)*d,T.derivative(0)+(t-y)*b.derivative(0),-S.derivative(1)-(s-y)*c.derivative(1))
    E[2,0]=T; E[0,2]=-S
    X1=(2*x-y-z)*t*s-(x*y+x*z-2*y*z)*(t+s)+x*x*(y-z)+2*z*z*(x-y)
    X2=(x+y-2*z)*t*s-(2*x*y-x*z-y*z)*(t+s)+2*x*x*(y-z)+z*z*(x-y)
    p=c*T;q=-b*S
    U=[jet(-d*X1/2,p,q),jet(d*X2/2,p,q),jet(d*(X1-X2)/2,-2*p,-2*q)]
    Z=t*s*(s+t)-y*(s*s+t*t)-2*(x+z)*s*t+(x*y+x*z+y*z)*(s+t)-2*x*y*z
    J=lambda t,s:3*s*s-2*s*t-4*y*s+2*y*t+x*y+y*z-x*z
    w=-6*(x-z)*t*s
    fields=[jet(-3*(x-z)*(s-y)*b),jet(-3*(x-z)*(t-y)*c),jet(0),jet(0),
            jet(w*J(t,s),-w*Z,2*w*S),jet(w*J(s,t),2*w*T,-w*Z),U[-i],U[1-i]]
    rods(fields)
    # multiply through by m, since the two mixed entries were entered as m times their values
    for j in [0,1,2,3,6,7]:fields[j]={k:M*v for k,v in fields[j].items()}
    for h,op in enumerate(ops):
        r=compose(op,fields)
        for key,H in [((3,0),deriv(E,0)),((2,1),deriv(E,1)),((2,0),E)]:r=sub(r,H,key)
        assert not any(r.values()),(i,h)
    print('operator',i,'all 6 lowered curvature contractions and both rods exact')
ops=list(cv.system((L,R(0),R(-1)),2,4))
for j,records in enumerate(json.load(open('sectors/data/sol22L.json'))):
    f=[0*o for _ in range(8)]
    for name,i,k,p,q in records:
        assert q==['1']
        h={'att':0,'aff':2,'hts':3,'u1':6,'u2':7}[name]
        val=sum(a**n*Q(y) for n,y in enumerate(p))
        f[h]+=val*t**i*s**k
        if h and i!=k:f[h]+=(-1 if h<=3 else 1)*val*t**k*s**i
    f[1]=-f[0].compose(s,t,a,M)
    C=[a*a/6-o/3,a*a/3-o/6][j]
    assert (f[0]-f[2]+C*d**4).degrees()[0]<=2
    assert (f[1]-f[2]-C*d**4).degrees()[1]<=2
    f[2]-=C*(t+s)*d**3
    f[4]=2*C*s*t*s*d*d
    f[5]=-2*C*t*t*s*d*d
    F=list(map(jet,f))
    rods(F)
    assert all(not compose(op,F)[0,0] for op in ops)
    assert [f[n][3,3,0,0] for n in (6,7)]==[1-j,j]
    print('quadrupole',j,'corrected equations, both spin tests, leading and rod conditions exact')
