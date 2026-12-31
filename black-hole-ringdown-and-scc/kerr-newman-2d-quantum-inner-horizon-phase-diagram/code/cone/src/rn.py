"""Independent RN Weyl diagnostic. Regular-regular Wronskian projection,
scalar Taylor continuation and asymptotic matching. Numerical, not interval proof."""
from flint import acb as C,arb as R,ctx
from mpmath import mp
import sys

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

I=C(0,1)
def mid(z):return C(z.real.mid(),z.imag.mid())
def mode(d,w,k,N):
    # f'' Delta + (r-1-2i w r^2) f' - k^2 f=0, k=j+1/2.
    rp=1+d;rm=1-d;v=2*I*w;kk=k*k
    def reg(t,h):
        r=1+t; first=v*r*r; second=2*v*r
        cm=C(0);c=C(1);f=c;df=C(0)
        for n in range(1,3*N+int(10*float(w))+1):
            b=h*((kk-(n-1)*(n-1-second))*c+v*h*(n-2)*cm)/(n*((2*n-1)*t-first))
            cm,c=c,b;f+=b;df+=n*b
        return mid(f),mid(df/h)
    fo,uo=reg(d,-d);fi,ui=reg(-d,d)
    def sq(z):return z.real**2+z.imag**2
    for f,u in [(fo,uo),(fi,ui)]:
        require(abs(sq(f)+d*d/kk*sq(u)-1)<R('1e-27'),(w,k,f,u))
    leak=d*d/kk*sq(fi*uo-fo*ui)
    occ=1/(1+(2*R.pi()*w*rm*rm/d).exp())
    # imaginary ray, avoid the numerically explosive real-axis oscillatory branch
    y=min(d,R(2)/w);f,u=reg(d,I*y)
    stop=R(48)/w
    while y<stop:
        dy=min(y*R('0.39'),R(4)/(w*(1+2/y+1/(y*y+d*d))),stop-y)
        z=rp+I*y;h=I*dy;b=z-1;D=(z-rp)*(z-rm)
        if dy<R('1e-35'):break
        mult=h/D;P=v*z*z-b;V=2*v*z
        cm=C(0);c=f;cp=u*h
        value=c+cp;dp=cp
        for n in range(N):
            b2=mult*((P-2*n*b)*(n+1)*cp+h*((kk-n*(n-V))*c+v*h*(n-1)*cm))/((n+1)*(n+2))
            value+=b2;dp+=(n+2)*b2
            cm,c,cp=c,cp,b2
        f,u=mid(value),mid(dp/h);y=(y+dy).mid()
    # slow exterior expansion, r^-n. Drop the exponentially small outgoing branch.
    z=rp+I*y;A=C(1);B=C(0);D=C(0);g=A
    for n in range(30):
        T=((kk-n*n)*A+(n-1)*(2*n-1)*B/z-(1-d*d)*(n-1)*(n-2)*D/(z*z))/(v*(n+1)*z)
        g+=T;A,B,D=T,A,B
    gamma=sq(g/f)
    require(0<gamma<R('1.00000000001'),(w,k,gamma))
    return float(w*gamma*(leak-occ))
def run(q,ng,kmax,top,N):
    ctx.threads=1;ctx.prec=256 if N<100 else 384
    mp.dps=50;d=(1-R(q)**2).sqrt();kap=d/(1-d)**2
    nd,wt=mp.gauss_quadrature(ng,'legendre')
    grid=[0,.03,.1,.25,.5,1,2,3.5,5,6.5,8.5,10.5,13]
    total=0.
    print('Q',q,'N',N,'nodes',ng,'kmax',kmax,'top',top,flush=True)
    for k in range(1,kmax+1):
        block=[]
        for l,h in zip(grid,grid[1:]):
            if h>top:break
            part=0.
            for x,b in zip(nd,wt):
                w=kap*(R(str(x))*(h-l)+h+l)/2
                part+=float(b)*mode(d,w,k,N)
            block.append(part*(h-l)/2*2*k/float(4*R.pi()**2*(1-d)**2*kap))
        total+=sum(block)
        print(k,'C_k=%.10g'%sum(block),'cum=%.10g'%total,'bins',*(f'{v:.3g}' for v in block),flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]))
