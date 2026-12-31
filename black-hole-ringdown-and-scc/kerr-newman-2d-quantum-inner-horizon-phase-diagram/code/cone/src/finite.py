"""Re-evaluate the coupled projected ODE. Endpoints exact in angle.
Use a helicity sum, independent weights and complex balls through contraction.
Recentering and series truncation still prevent a certified error estimate."""
import latcheck as L
from flint import arb as R, acb, ctx
from sys import argv

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

al,d,m,s,hi=argv[1:6]
m,hi=int(m),int(hi)
nt=int(argv[6]) if len(argv)>6 else 120
ctx.prec=int(argv[7]) if len(argv)>7 else 640
u=L.gamma_trace(d,al,m,s,hi=hi,NT=nt)
def harmonics(sp,c):
    X=u['X'+str(sp)]
    z=1-c*c
    v=1-(1 if m>0 else -1)*c
    if sp==1:
        w=[3*z/2,3*v*v/4,5*v*v*z/4]
    else:
        w=[15*z*z/8,5*v*v*z/4,5*v**4/16]
    h=[w[abs(m)].sqrt()]
    for k in range(X.nrows()-1):
        h.append(((c-X[k,k].real)*h[k]-(X[k,k-1].real*h[k-1] if k else 0))/X[k,k+1].real)
    return h
def dens(c):
    total=R(0)
    for k,name,q in [(1,'KJ',u['Q2']),(2,'AJ',R(1)/4)]:
        H=harmonics(k,c)
        for j,ell in enumerate(u['lab']):
            if ell>2:continue
            val=sum((b*u[name][i,j] for i,b in enumerate(H)),acb(0))
            total+=q*(val.real**2+val.imag**2)/u['wt'][j]
    return total*u['norm']
a,b,w=map(R,(al,d,s))
x=w-m*a
out=[]
for c in [R(1),R('0.6'),R(0)]:
    P=(3*c*c-1)/2
    D=[1-P,1+P/2,0][abs(m)]
    Q=[1-P,1-P/2,1+P][abs(m)]
    interference=3*m*a*x*P if abs(m)==1 else R(0)
    base=(4+x*x)*D+((4-m*m)*a*a+w*w)*Q
    obs=(dens(c)+dens(-c))/2
    weight=4*w**3*x*(1+x*x)*b**8/9
    if c==1 and m==0:
        require(obs.contains(0))
        out.append('axis-zero')
    else:
        ratio=obs/(weight*(base-interference))
        require(abs(ratio-1)<40*b)
        out.append(ratio.mid().str(13,radius=False))
        if c==1 and abs(m)==1:
            out.append('flipped='+ (obs/(weight*(base+interference))).mid().str(10,radius=False))
print(al,d,m,s,hi,nt,ctx.prec,*out,flush=True)
