"""Numerical cross-check. No project imports, no tables, no Leaver CF.
Two-pole angular matching and unscaled physical Teukolsky shooting.
Arbitrary precision midpoints, not interval certificates."""
from pathlib import Path
import sys
from flint import acb as C, arb as R, acb_poly as Poly, ctx
from multiprocessing import Pool
import json
I=C(0,1)
def secant(f,z,tol):
    z=z.mid()
    x=(z+C('0.00001','-0.00001')).mid()
    u=f(x)
    for it in range(24):
        v=f(z)
        if v==0:return z
        step=(v*(z-x)/(v-u)).mid()
        x,z,u=z,(z-step).mid(),v
        assert z.is_finite()
        if abs(step)<R(tol):return z
    raise ValueError(str(z))

def angular(c,A,order):
    # S=(1+u)^2 y, u=sign*(1-t). Frobenius solution from each pole.
    def side(sign):
        V=c*c+4*sign*c+A-4
        D=-2*c*c-4*sign*c
        L=c*c
        p,q,r=C(1),C(0),C(0)
        y,dy=p,q
        for n in range(order):
            p,q,r=(((n*(n+5)-V)*p-D*q-L*r)/((n+1)*(2*n+6-4*sign))).mid(),p,q
            y+=p
            dy-=sign*(n+1)*p
        return y.mid(),dy.mid()
    x,u=side(1)
    y,v=side(-1)
    return (x*v-y*u).mid()

def physical(a,w,A,center):
    r=Poly([center,1])
    d=r*r-2*r+a*a
    k=(r*r+a*a)*w-2*a
    p=d*d
    q=-2*d*(r-1)
    v=k*k+4*I*(r-1)*k-d*(8*I*w*r+A+a*a*w*w-4*a*w)
    return p,q,v

def outgoing(a,w,A,z,order):
    # R=exp(iwr)*r^b sum c[k]/r^k in the PHYSICAL radial equation
    p,q,v=physical(a,w,A,0)
    v=v+I*w*q-w*w*p
    q=q+2*I*w*p
    b=3+2*I*w
    c=[C(1)]
    for k in range(1,order+1):
        u=C(0)
        for j in range(1,min(5,k)+1):
            g=b-k+j
            u+=(p[5-j]*g*(g-1)+(q[4-j]*g if j<=4 else 0)+(v[3-j] if j<=3 else 0))*c[k-j]
        c.append((u/(2*I*w*k)).mid())
    f=Poly(c)
    y=f(1/z)
    E=(I*w*z).exp()*z**b
    return (E*y).mid(),(E*((I*w+b/z)*y-f.derivative()(1/z)/z**2)).mid()

def evaluate(data,t,g):
    f=Poly(data)
    return (t**g*f(t)).mid(),(t**(g-1)*(g*f(t)+t*f.derivative()(t))).mid()

def shoot(a,w,A,N,T,match):
    h=(1-a*a).sqrt()
    rp=1+h
    g=2-I*(rp*w-a)/h
    p,q,v=physical(a,w,A,rp)
    data=[C(1)]
    for k in range(1,N+1):
        u=C(0)
        for j in range(1,min(k,4)+1):
            d=g+k-j
            u+=(p[2+j]*d*(d-1)+q[1+j]*d+v[j])*data[k-j]
        d=g+k
        data.append((-u/(p[2]*d*(d-1)+q[1]*d+v[0])).mid())
    def move(z,y,dy):
        while abs(z-match)>R('1e-80'):
            left=match-z
            step=min(abs(z-rp).mid()/3,R(6))
            t=left if abs(left)<step else (left*step/abs(left)).mid()
            p,q,v=physical(a,w,A,z)
            co=[(p[j],q[j-1],v[j-2] if j>=2 else C(0)) for j in range(1,7)]
            data=[y,dy]
            for k in range(2,N+1):
                u=C(0)
                for j,(P,Q,V) in enumerate(co[:k],1):
                    d=k-j
                    u+=(P*(d*(d-1))+Q*d+V)*data[d]
                data.append((-u/(p[0]*(k*(k-1)))).mid())
            y,dy=evaluate(data,t,0)
            z=(z+t).mid()
        return y,dy
    t=C(h/2)
    y,v=move(C(rp)+t,*evaluate(data,t,g))
    z=C(match-T,T)
    b,d=move(z,*outgoing(a,w,A,z,T*2))
    return ((y*d-v*b)/(match**2-2*match+a*a)).mid(),(y/b).mid()

def solve(job):
    spin,n,level=job
    ctx.prec=[420,570][level]
    a=R(spin)
    N,T,m=[(160,56,3),(202,72,4)][level]
    w0=C(*((['.504','-.708'] if n==5 else ['.956','-.116']) if a>R('.99') else
          (['.538','-.749'] if n==5 else ['.598','-.779'])))
    if n==0:w0=C('.374','-.089') if a==0 else C('.586','-.076')
    def data(w):
        c=a*w
        A=secant(lambda x:angular(c,x,2*N),4-8*c/3-c*c*R('.75'),'1e-63')
        return shoot(a,w,A,N,T,m),A
    w=secant(lambda z:data(z)[0][0],w0,'1e-36')
    (res,amp),A=data(w)
    delta=R('1e-23')
    dw=(data(w+delta)[0][0]-data(w-delta)[0][0])/(2*delta)
    B=I*amp/dw
    assert B.is_finite()
    return [spin,n,level,*[[x.real.mid().str(48,radius=False),x.imag.mid().str(48,radius=False)] for x in (w,A,B,res/dw)]]

if __name__=='__main__':
    jobs=[(s,n,i) for i in [0,1] for s in ['.896915','.897667','.898955','.89951','.999','.9','0','.8'] for n in ([5,6] if s not in ['0','.8'] else [0])]
    if 'test' in sys.argv:print(solve(jobs[0]))
    else:
        with Pool(5) as pool:
            for r in pool.imap_unordered(solve,jobs):print(json.dumps(r),flush=True)
