"""Independent calculation. Forward jets in Arb and joint adaptive subdivision."""
from flint import arb as A, arb_series as J,ctx
from fractions import Fraction as F
import os
ctx.prec=288
ctx.cap=2
ctx.threads=1
def hull(t):
    return A(str(t[0])).union(A(str(t[1])))
def value(X,axis=None,N=400,den=65536):
    x,a,d,y=[J([v,int(axis==i)],prec=2) for i,v in enumerate(X)]
    l=2+x+d
    sq=lambda r:r*r+a*a
    h=1/(1+x+x*x+(1+d)*l+a*a)
    K=lambda r:h*(r-x)*(r+l)
    L=lambda r:1/(r-x)+1/(r+l)-2*r/sq(r)
    phi=lambda u:(1+d*u*(1-u)*L(1+d*u))/2
    # Interval images, discard computed derivatives, differentiate the fixed point implicitly.
    u=A(0).union(A(1))
    for j in range(9): u=phi(J([u],prec=2))[0]
    D=phi(J([u,0],prec=2))[1]
    R=1+d*u
    r0=R[0]
    dl=-1/(r0-X[0])**2-1/(r0+l[0])**2+2*(r0*r0-X[1]**2)/sq(R)[0]**2
    den0=1-d[0]*((1-2*u)*L(R)[0]+d[0]*u*(1-u)*dl)/2
    assert den0>0
    u=J([u,D/den0],prec=2)
    s=1+d*u
    r=1+d*y
    tau=d*L(s)
    B=1-2*y+tau*y*(1-y)
    C=sq(r)*(4-2*tau*(1-2*y)-tau*tau*y*(1-y))/K(r)
    E=(u*(1-u)*K(s)/sq(s)).sqrt()
    t=h*(sq(r)+2*r*s+3*s*s)+(d*E)**2-1
    v=(t/sq(r)).sqrt()
    j=(y-u)*v
    jp=v+d*j*(h*(r+s)/t-r/sq(r))
    g=(1+h*a*a-(d*E)**2).sqrt()
    p=(1+j*j*C)/(d*(E-B*j))
    return (jp/2+2*(r*d*j-a*g)/sq(r)+N*d*d*(y-u)*j-p/den)[int(axis is not None)]
def witness(d,y,N,den):
    return value(list(map(A,['.22','.21',d,y])),None,N,den)
new=witness('.01','.1634',400,65536)
old=witness('.01744','-.01',120,2**24)
print('new',new,'old',old,'ratio floor/old',A('.00272')/old)
assert new>A('.0027265') and new<A('.002727') and old>0 and A('.00272')/old>2477
assert witness('.01','.1634',400,32768)<0
stats=[0,0,0,0]
def prove(box,depth=0):
    X=list(map(hull,box))
    assert depth<32
    # Determine signs without assuming the south minimizer; collapse monotone axes.
    for i in range(4):
        if box[i][0]==box[i][1]: continue
        di=value(X,i)
        if di<0 or di>0:
            end=box[i][int(di<0)]
            box[i]=(end,end)
            X[i]=A(str(end))
    mid=[A(str((a+b)/2)) for a,b in box]
    result=value(mid)
    costs=[]
    for i,(a,b) in enumerate(box):
        cost=A(0) if a==b else abs(value(X,i))*A(str((b-a)/2))
        costs.append(float(cost.upper()))
        result-=cost
    if result>A('.002721'):
        stats[0]+=1
        stats[1]=max(stats[1],depth)
        stats[2]+=int(box[0][0]==box[0][1] and box[1][0]==box[1][1])
        return result.lower()
    i=costs.index(max(costs))
    a,b=box[i]
    assert b>a
    stats[3]+=1
    return min(prove(box[:i]+[t]+box[i+1:],depth+1) for t in ((a,(a+b)/2),((a+b)/2,b)))
box=[tuple(map(F,b)) for b in [('.21','.22'),('.2','.21'),('.01','.03'),('-.01','1.01')]]
def parts(t,n):
    a,b=t
    return [(a+i*(b-a)/n,a+(i+1)*(b-a)/n) for i in range(n)]
print('south bound',min(prove(box[:2]+[d,y]) for d in parts(box[2],8) for y in parts(box[3],21)),'leaves/maxdepth/collapsed/splits',stats)
z=F(1,65536)
assert min(F('.002721')-10*z*z,F('.70')-F('.25')-10*z*z*62501,F('.25')-F('.2'),F('.10'))>F('.00272')
assert 30-F('.25')-10*z*z*62500>0
eta=F(1,10**8)
lam=10**16
D=F(5,10**14)
for X,Y,Z in [(F(1,4)-eta*10**6,lam*F('.00272')-10**12-eta*10**13-192,3*10**5+4*eta*10**12),
              (F(12,10**6)*eta,lam//5,1+8*eta)]:
    assert X/2>D and Y-Z**2/(2*X)>1
    print('Young',X/2,Y-Z**2/(2*X))
R=10**30
assert max(2*(1+9*eta+3*lam//2)/D,(1+11*eta)**2/D**2)<R
assert 2*R+3200*(1+lam**2)*R**2<10**96
print('BULK-OK')
