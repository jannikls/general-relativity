"""Direct real-segment Wronskian test. No Riccati solver or project imports."""
from flint import arb as A, acb as C, ctx
from pathlib import Path
import sys,math
ctx.prec=int(sys.argv[1])
files=Path(sys.argv[2])/'angular'/sys.argv[1]
def demand(x,*why):
    if not x: raise ArithmeticError(why)
def lowest(c):
    # Closed Jacobi bands. Eliminate from infinity toward ell=2.
    size=128
    d=[A(4)/(j*(j+1)) for j in range(2,size+4)]
    l=[(j*j-4)/(j*A(4*j*j-1).sqrt()) for j in range(2,size+4)]
    diag=[];near=[];far=[]
    for i in range(size):
        diag.append((i+2)*(i+3)+2*c-4*c*d[i]+c*c*(1-d[i]**2-l[i]**2-l[i+1]**2))
        near.append(-c*l[i+1]*(4+c*(d[i]+d[i+1])))
        far.append(-c*c*l[i+1]*l[i+2])
    k=c*(4+c)
    demand((size+2)*(size+3)-2*c-k>10)
    def pivot(x,charge):
        h=[v-x for v in diag];u=near[:]
        h[-1]-=charge;h[-2]-=charge
        for i in range(size-1,0,-1):
            demand(h[i]>0,'pivot',i,h[i])
            h[i-1]-=u[i-1]**2/h[i]
            if i>=2:
                h[i-2]-=far[i-2]**2/h[i]
                u[i-2]-=far[i-2]*u[i-1]/h[i]
        return h[0]
    low=A(4);high=A(6)
    demand(pivot(low,k)>0 and pivot(high,0)<0)
    for it in range(170):
        mid=(low+high)/2
        if pivot(mid,k)>0:low=mid
        elif pivot(mid,0)<0:high=mid
        else:break
    demand(high-low<A('1e-36'),'bracket',high-low)
    return low.union(high)
def enlarge(f,df,n,q,h):
    demand(q<1 and q>0)
    r=h*q/(1-q)
    def err(z):
        a=A(0,z.upper());return C(a,a)
    return f+err(r),df+err(r*(n+1/(1-q)))
def connection(a,u,q):
    d=(1-a*a).sqrt(); e=a/(2*(u*d).sqrt()); K=1/e**2
    P=4*u/(1+d); t=(P/2-2*a)/d
    beta=q-2-6*u/a # beta/e
    T=t+P+K
    # y=e z. Inner outgoing solution y^s F(y), outer regular H(1-y).
    y=min(A('.35'),3*e); x=1-y; s=C(2,-t)
    b=C(2,P);c=C(beta,-3*P/2)
    f=C(1);df=C(0);v=C(1);w=C(0)
    n=256
    for j in range(1,n+1):
        m=s+j
        w,v=v,((m-1)*(m-2-b)-c)*y*v/(j*m)-C(0,K)*(m-5)*y*y*w/(j*m)
        f+=v;df+=j*v
    L=(1+(abs(s)+1)/n)*(1+(abs(s)+2+abs(b))/n)+abs(c)/n**2
    R=K*(1+(abs(s)+5)/n)/n
    r=A(4)/5
    demand(L*y/r+R*y*y/r**2<1)
    f,df=enlarge(f,df,n,r,max(abs(w).upper(),abs(v).upper()))
    # Backward-coordinate series with scaled first differences. No large cancellation.
    v=C(1);delta=C(1);h=C(1);dh=C(0)
    N=max(450,math.ceil(24/float(y)))
    for j in range(1,N+1):
        delta=x*(C(4-3*j-beta,j*t+5*P/2)*v-C(0,(j-5)*K)*delta)/C(j*(j-2),-j*T)
        v=x*v+delta; h+=v;dh+=j*v
    den=((N-2)**2+T**2).sqrt()
    p=(3+abs(t)+(4+abs(beta)+5*P/2)/N)/den
    m=K/den
    z=y/2
    r=max((x*(1+p+m*z)).upper(),(x*(p/z+m)).upper())
    h,dh=enlarge(h,dh,N,r,max(abs(v).upper(),(abs(delta)/z).upper()))
    # d/dy and Abel's identity, |Wr|=|A(2-it)| y(1-y)
    W=h*(s*f+df)/x+y*dh*f/x**2
    power=T*(1+T*T)*abs(W)**2/(4+t*t)
    return power/(1+t*t)+t/(-2*A.pi()*t).expm1()
index=(files/'index.txt').read_text().splitlines()
for i,a in [(0,A(99)/10000),(19,A(39)/200),(29,A(1580)/6341)]:
    j=next(j for j,r in enumerate(index) if r.startswith(str(i)+' 0 '))
    row=list(map(int,(files/'jobs.txt').read_text().splitlines()[j].split()))
    u=(A(row[4])/row[5]+A(row[6])/row[7])/2
    q=lowest(u/a)
    demand(A(row[8])/10000<q<A(row[9])/10000)
    lower,upper=map(float,(files/'gain.txt').read_text().splitlines()[j].split()[:2])
    val=connection(a,u,q)
    print(ctx.prec,i,'a',a.str(12),'u',u.str(10),'Qhat',q.str(18),'D',val.str(17),'target',lower,upper,flush=True)
    demand(A(lower)<val<A(upper),'D',val)
print('PASS independent Frobenius checks')
