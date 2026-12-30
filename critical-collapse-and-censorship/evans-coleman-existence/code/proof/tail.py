"""Directed integer Riccati comparison for the unbounded frequency range."""
from dyadic import B, P, S
from pathlib import Path
assert __debug__
def pos(x):
    return B.raw(max(0,x.h),max(0,x.h))
def up(x):
    return x.upper()
class J:
    # second jet in t, with ordinary derivatives
    def __init__(self,x,v=0,w=0):
        self.x,self.v,self.w=map(B,(x,v,w))
    def __neg__(a):return J(-a.x,-a.v,-a.w)
    def __add__(a,b):
        if isinstance(b,J):return J(a.x+b.x,a.v+b.v,a.w+b.w)
        return J(a.x+b,a.v,a.w)
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if isinstance(b,J):
            return J(a.x*b.x,a.x*b.v+a.v*b.x,a.x*b.w+2*a.v*b.v+a.w*b.x)
        return J(a.x*b,a.v*b,a.w*b)
    __rmul__=__mul__
    def __truediv__(a,b):
        if isinstance(b,J):
            x=a.x/b.x
            v=(a.v-x*b.v)/b.x
            return J(x,v,(a.w-x*b.w-2*v*b.v)/b.x)
        return a*(B(1)/b)
def atlas():
    lines=Path(__file__).with_name('fields').read_text().splitlines()
    for i in [*range(12),16,15,14,13,12]:
        x,h=map(int,lines[3*i].split())
        polys=[]
        for j in (1,2):
            v=P([B(s) for s in lines[3*i+j].split()])
            pp=[]
            for k in range(3):
                pp.append((v.truncate(100),sum(map(abs,v.coeffs()[100:]),B(0)).upper()))
                v=v.derivative()
            polys.append(pp)
        yield B(x)/512,B(h)/512,polys
def fields(chart,t):
    x,h,fields=chart
    z=(t-x)/h
    assert abs(z)<B('.801')
    def at(PP):
        return J(*[(p(z)+B(0,e+B('1e-68')))/(h**i) for i,(p,e) in enumerate(PP)])
    a,n=map(at,fields)
    t=J(t,1)
    d=1-a
    l=-B(1)/2-3*a/2+2*t*n/3
    b=l/d
    N=t*n
    c=(36-45*t-18*a*t-9*a*a*t+N*(12*a*a*t+9*a*(t+1)+15*t-45)
           +(1-t)*N*N*(4*a*a+8*a-10))/(18*d*d)
    return b,c
charts=list(atlas())
kap=fields(charts[-1],B(1))[0].x
assert B('1.099')<kap<B('1.100')
def polys(chart,t):
    b,c=fields(chart,t)
    T=J(t,1)
    u=B(1)/2+(kap-2)*T+3*T*T/2
    return b,c,u,(1-T)*b,(1-T)*c
def hull(x,y):
    return B.raw(min(x.l,y.l),max(x.h,y.h))
def bounds(chart,w,omega):
    t=w*w
    b,c,u,G,v=polys(chart,t)
    assert b.x>0 and u.x>0 and v.x+16*t>0
    # h = V+2 U_y, k = w*(-V_y/2-U V)/2.
    if t>B('.66'):
        if t>B('.984'):
            b0,c0,u0,_,_=polys(chart,hull(t,B(1)))
            m=b0.v-u0.v
            dm=(b0.w-u0.w)/2
        else:
            m=(u.x-b.x)/(1-t)
            dm=(u.v-b.v+m)/(1-t)
        h=(c.x+2*b.x*(2*t*u.v-u.x))/t
        r=m/t
        k=-(b.x*c.v+c.x*r)/2
        dk=-(b.v*c.v+b.x*c.w+c.v*r+c.x*(dm-r)/t)/2
        K=c.x*h/4+(2*u.x-G.x)*k+2*b.x*t*((1-t)*dk-2*k)
        # h,k,K above have been divided by 1-t, (1-t)^2, (1-t)^2.
        k0=k*(1-t)**2
        h0=h*(1-t)
        scale=(1-t)**2
    else:
        if t<B('.0015'):
            _,_,u0,G0,v0=polys(chart,hull(B(0),t))
            m=u0.v-G0.v
            dm=(u0.w-G0.w)/2
            h=(v0-2*G0*u0).v+4*G.x*u.v
        else:
            m=(u.x-G.x)/t
            dm=(u.v-G.v-m)/t
            h=(v.x-2*G.x*u.x)/t+4*G.x*u.v
        k=-(G.x*v.v+m*v.x)/2
        dk=-(G.v*v.v+G.x*v.w+dm*v.x+m*v.v)/2
        K=v.x*h/4+(2*u.x-G.x)*k+2*t*G.x*dk
        k0=k
        h0=h
        scale=B(1)
    den=(omega**2*t+pos((u.x-w).lower())**2).lower()
    assert den>0
    residual=abs(K)/den+abs(k*h0)*t/(den*den.sqrt())+abs(k*k0)*t/den**2
    factor=1/den
    if t>0:factor=min(factor,up(1/(8*omega**2*t)))
    L=1+max(pos(k0)*factor,pos(-k0)/den)*w
    if not (v.x>0 and u.x>w):
        L+=pos(-v.x*(u.x-w))/(2*t*w*omega**2)
    return b.x,up(L),up(residual),scale
def run(M=4096):
    omega=B('7.8')
    n=0
    first=True
    for chart in reversed(charts):
        x,h,_=chart
        a=x.sqrt()
        c=(x+h*4/5).sqrt()
        if h<0:a,c=c,a
        steps=1+(M*(c-a)).h//S
        print('chart',float(x),steps,flush=True)
        for i in range(steps):
            z=c-(c-a)*i/steps
            y=c-(c-a)*(i+1)/steps
            w=hull(y,z)
            b,L,E,scale=bounds(chart,w,omega)
            if y>B('.998'):
                if first: print('start',E,L,b,flush=True)
                first=False
                C=B('.5')
                assert E+(2*L-4*w*b)*C+scale*C*C<0,(w,E,L,b)
                q=up((1-y*y)**2*C)
            else:
                r=up(E*scale)
                d=up((z-y)/(b*(1-w*w)))
                # Supersolution by a line, with slope bounded at its far end.
                def inc(v):return up(d*(r+2*L*v+v*v))
                m=q+inc(q)*2
                assert m>q+inc(m),(n,w,q,d,r,L,m)
                q=q+inc(m)
                assert q<100,(n,w,q,r,L)
            n+=1
            if n%500==0:print('step',n,w,q,flush=True)
    print('PASS high frequencies',n,q,'limit',omega)
if __name__=='__main__':run()
