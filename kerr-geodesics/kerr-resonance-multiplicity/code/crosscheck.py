"""Independent directional-series check of the values and Jacobians at four centers."""
from certify_cusp import B, ctx, TM, starts, refine, evaluate, pm, val
from flint import arb_series as Series
if not __debug__:
    raise RuntimeError("Run without -O")
ctx.cap=4
N=1200
coeffs=[B(1)]
for n in range(1,N):
    coeffs.append(coeffs[-1]*(4*n-3)*(4*n-1)/(16*n*n))

def H(x):
    # Direct positive series plus the tail of the geometric majorant
    m=abs(x[0]).upper()
    assert m<B('.9')
    y=Series([m,1])
    err=y**N/(1-y)
    z=Series([coeffs[-1]])
    for c in reversed(coeffs[:-1]):z=z*x+c
    u=Series([0]+[abs(x[i]) for i in range(1,4)])
    tail=Series([err[3]])
    for i in [2,1,0]:tail=tail*u+err[i]
    return z+Series([pm(tail[i]) for i in range(4)])

def direction(z,roots,d):
    a,e,l,q=[Series([x,v]) for x,v in zip(z,d)]
    w=1-e*e
    A=a*a*w
    C=(l-a*e)**2+q
    J=l*l+A+q
    def lift(x):
        r=Series([x])
        for _ in range(2):
            P=e*(r*r+a*a)-a*l
            delta=r*r-2*r+a*a
            r=r-(P**2-delta*(r*r+C))/(4*r*e*P-2*(r-1)*(r*r+C)-2*r*delta)
        return r
    g,b=map(lift,roots)
    X=1-w*(g+b)/2
    Y=J-2*X*(g+b)-w*g*b
    D=Y-X*(g+b)+w*g*b
    S=X*X-w*Y
    nu=(D/J).sqrt()*H(4*A*q/(J*J))/H(S*((g-b)/D)**2)
    return nu.log(),S,nu

def agree(x,y):
    assert x.overlaps(y) and abs(x-y)<B('1e-28'),(x,y)

def test(name):
    kind='fixed' if name=='escape' else name
    z=refine(kind,starts[name])
    f,j,p=evaluate(list(map(TM,z[:4])),list(map(TM,z[4:])))
    f=list(map(val,f))
    j=[list(map(val,row)) for row in j]
    def run(d):
        return direction(z[:4],list(map(val,p[:2])),d)
    q=[0,0,0,1]
    y,s,nu=run(q)
    for x,v in zip(f,[nu[0]-B('2/5'),y[1],2*y[2],s[0]]):agree(x,v)
    for row,v in zip(j,[nu[1],2*y[2],6*y[3],s[1]]):agree(row[3],v)
    for i in range(3):
        d=[int(i==k) for k in range(4)]
        u,h,t=run(d)
        plus=run(d[:3]+[1])[0]
        minus=run(d[:3]+[-1])[0]
        # degree-2 odd and degree-3 even parts in the Q direction
        for row,v in zip(j,[t[1],(plus[2]-minus[2])/2,plus[3]+minus[3]-2*u[3],h[1]]):
            agree(row[i],v)
    print(name,'all residuals and 16 Jacobian entries agree within 1e-28')

if __name__=='__main__':
    for name in starts:test(name)
