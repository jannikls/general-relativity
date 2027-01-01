"""Use python-flint. Run once for each precision. No dependence on the reference solvers."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import acb as C, arb as R, ctx
import flint, sys, platform, json
from time import monotonic
I=C(0,1)
def center(w): return C(w.real.mid(),w.imag.mid())
def fmt(v,n=12): return v.mid().str(n,radius=False)
def pair(z,n): return [fmt(z.real,n),fmt(z.imag,n)]
def parameters(z,m,case):
    # z is ADM mass times angular frequency
    if case=='sol':
        w=z/25
        return w,1443, C(abs(m)),m-R(3900).sqrt()*w,4,320,25
    chi=R(3900).sqrt()/625 if case=='Kerr' else R(0)
    M=1/(1-chi*chi).sqrt()
    a=chi*M
    w=z/M
    return w,7*M*M,-I*((M+1)*z-a*m/2),I*((M-1)*z-a*m/2),-a*a,0,M

def angular(z,L,m,case,size):
    if case=="Schw": return 6-L  # selected l=2 eigenvalue, diagonal system
    # determinant of Galerkin truncation in normalized P_l^|m|. c^2 projected
    # AFTER multiplication, retaining the top row excursion through l_max+1.
    w,_,_,_,a,b,_=parameters(z,m,case)
    a,b=w*w*a,w*w*b
    lo=abs(m)
    e=[(R((l+1)**2-m*m)/((2*l+1)*(2*l+3))).sqrt() for l in range(lo,lo+size+1)]
    diag=[l*(l+1)-L+a*(e[i]**2+(e[i-1]**2 if i else 0)) for i,l in enumerate(range(lo,lo+size))]
    off=[b*u for u in e]
    det=C(1)
    for k in range(size-1,-1,-1):
        p=diag[k]
        det*=p/((lo+k+1)**2)
        if k:
            t=off[k-1]/p
            diag[k-1]-=off[k-1]*t
            if k>=2:
                v=a*e[k-1]*e[k-2]
                off[k-2]-=v*t
                diag[k-2]-=v*v/p
    return det

def coeffs(z,L,m,case):
    w,K,mu,g,_,_,_=parameters(z,m,case)
    j=I*w
    B=2*I*z-1
    return (2*mu, 4*j+2*B-4*mu, 2*(mu-B),
        B*(1-2*j+2*mu)+4*j*mu-mu*mu+g*g-j*j*(K+1)-L, (B-mu)**2-g*g,w)

def radial(z,L,m,case,N):
    a,b,d,f,g,w=coeffs(z,L,m,case)
    # Finite Dirichlet closure, with no tail approximation
    t=C(0)
    for k in range(N,0,-1):
        den=f+k*(b-2*k)+(k+1)*(k+1+a)*t
        t=center(-(g+(k-1)*(k-1+d))/den)
    return f+(1+a)*t

def solve(z,L,m,case,n,s,goal):
    h=R(2)**(-ctx.prec//2)
    for it in range(14):
        f=center(radial(z,L,m,case,n))
        g=center(angular(z,L,m,case,s))
        fz=(center(radial(z+h,L,m,case,n))-f)/h
        fl=(center(radial(z,L+h,m,case,n))-f)/h
        gz=(center(angular(z+h,L,m,case,s))-g)/h
        gl=(center(angular(z,L+h,m,case,s))-g)/h
        det=fz*gl-fl*gz
        dz=(f*gl-g*fl)/det
        dl=(g*fz-f*gz)/det
        z,L=center(z-dz),center(L-dl)
        if max(abs(dz),abs(dl))<goal:
            return z,L,abs(det)
    raise ValueError((case,m,z,L))

# Independent check in the untransformed radial ODE, via polynomial differential
# operators. All jets use ordinary Taylor coefficients, not derivatives.
def translate(poly,y):
    from math import comb
    return [center(sum((comb(j,k)*poly[j]*y**(j-k) for j in range(k,len(poly))),C(0))) for k in range(len(poly))]
def evaluate(cs,h):
    v,d=C(0),C(0)
    for t in reversed(cs):
        d,v=center(h*d+v),center(v*h+t)
    return v,d
def shooting(z,L,m,case):
    w,k,mu,g,a,b,M=parameters(z,m,case)
    # A R'' + B R' + V R = 0 after multiplying by Delta
    ww=w*w
    A=[1,0,-2,0,1]
    B=[0,-2,0,2,0]
    V=[L-k*ww-2*(g*g+mu*mu),2*(g*g-mu*mu)-4*M*ww,(k-1)*ww-L,4*M*ww,ww]
    # Regular Frobenius solution evaluated at 1.75, with common (r-1)^mu divided out.
    P,Q,U=[translate(p,C(1)) for p in (A,B,V)]
    c=[C(1)]
    for j in range(1,ctx.prec):
        r=mu+j
        rhs=sum(c[j-i]*((P[2+i]*(r-i)*(r-i-1) if i<=2 else 0)+(Q[1+i]*(r-i) if i<=2 else 0)+U[i]) for i in range(1,min(4,j)+1))
        c.append(center(-rhs/(4*j*(2*mu+j))))
    reg,regp=evaluate(c,C('0.75'))
    regp+=mu*reg*4/3
    # Outgoing R = exp(j r) r^beta sum d_n/r^n. Collect by loss of powers.
    j=I*w
    beta=2*I*z-1
    def entry(s,k):
        def get(p,i): return p[i] if 0<=i<=4 else 0
        return (j*j*get(A,4-k)+j*get(B,4-k)+get(V,4-k)
                +s*(2*j*get(A,5-k)+get(B,5-k)) + s*(s-1)*get(A,6-k))
    assert abs(entry(beta,0))+abs(entry(beta,1))<R('1e-60')
    radius,angle,order=(66,'1.30',210) if ctx.prec==256 else (100,'1.48',340)
    y=center((I*R(angle)).exp()*radius/w)
    out=[C(1)]
    for n in range(1,2*radius-15):
        rhs=sum(out[n-i]*entry(beta-n+i,i+1) for i in range(1,min(5,n)+1))
        out.append(center(rhs/(2*j*n)))
    v,d=evaluate(out,center(1/y))
    d=center((j+beta/y)*v-d/(y*y))
    tail=abs(out[-1]*y**(1-len(out)))
    for step in range(64):
        h=C('1.75')-y
        dist=min(abs(y-1),abs(y+1)).mid()*R('0.37')
        last=abs(h)<=dist
        if not last: h=center(dist*h/abs(h))
        P,Q,U=[translate(p,y) for p in (A,B,V)]
        c=[v,d]
        for n in range(order):
            rhs=U[0]*c[n]+Q[0]*c[n+1]*(n+1)
            for i in range(1,5):
                if n+2<i: break
                r=n+2-i
                rhs+=P[i]*r*(r-1)*c[r]
                if r>=1: rhs+=Q[i]*(r-1)*c[r-1]
                if r>=2: rhs+=U[i]*c[r-2]
            c.append(center(-rhs/(P[0]*(n+2)*(n+1))))
        v,d=evaluate(c,h)
        scale=abs(v)+abs(d)
        y,v,d=center(y+h),center(v/scale),center(d/scale)
        if last: break
    assert last
    return abs(reg*d-regp*v)/(abs(reg*d)+abs(regp*v)),tail

def poles(z,L,m,case):
    # Independent angular check via pole series in 1 +/- cos(theta).
    w,_,_,_,a,b,_=parameters(z,m,case)
    u=abs(m)
    rows=[]
    for sign in (-1,1):
        s,t=a*w*w,sign*b*w*w
        x,y,c=C(0),C(0),C(1)
        val,der=C(1),C(0)
        for k in range(ctx.prec):
            x,y,c=y,c,center((((k+u)*(k+u+1)-L+s+t)*c-(2*s+t)*y+s*x)/(2*(k+1)*(k+u+1)))
            val+=c
            der+=(k+1)*c
        rows.append((val,der))
    (p,q),(r,s)=rows
    return abs(p*s+q*r)/((abs(p)+abs(q))*(abs(r)+abs(s)))

def run(bits):
    ctx.prec=bits
    ctx.threads=1
    print(json.dumps(dict(bits=bits,threads=ctx.threads,host='replay',machine=platform.machine(),
                          python=platform.python_version(),flint=flint.__version__,lib=flint.__FLINT_VERSION__)),flush=True)
    for case,l,m,x,y in jobs:
        start=monotonic()
        z,L=C(x,y),C(l*(l+1))
        result=[]
        for n,s in ([(300,18),(2100,28),(5000,44),(9600,62)] if case=='sol' else [(100,18),(250,28),(450,44),(800,62)]):
            z,L,det=solve(z,L,m,case,n,s,R('1e-48' if bits==256 else '1e-88'))
            result.append(z)
        rr,tail=shooting(z,L,m,case)
        control,_=shooting(z*(1+R('1e-12')),L,m,case)
        ar=poles(z,L,m,case)
        row=dict(case=case,l=l,m=m,z=pair(z,65),L=pair(L,65),decay=fmt(-1/z.imag,16),
                 shifts=[fmt(abs(u-v)) for u,v in zip(result,result[1:])],
                 cf=fmt(abs(radial(z,L,m,case,n))),ang=fmt(ar),shoot=fmt(rr),control=fmt(control),
                 asymptotic_last=fmt(tail),jac=fmt(det),seconds=round(monotonic()-start,3))
        print(json.dumps(row),flush=True)
        assert z.imag<0 and rr<R('1e-21') and ar<R('1e-45') and control>R('1e-14')
# Intentionally coarse initial guesses, including the particular 3,+3 branch.
jobs=[('sol',l,m,str(x),str(y)) for l,m,x,y in [
(0,0,.290,-.036),(1,-1,.610,-.020),(1,0,.631,-.005),(1,1,.993,-.174),
(2,-2,.941,-.009),(2,-1,.960,-.003),(2,0,.978,-.0003),(2,1,1.374,-.075),(2,2,1.673,-.329),
(3,-3,1.275,-.004),(3,0,1.320,-.00001),(3,1,1.754,-.027),(3,2,2.072,-.191),(3,3,2.583,-.711)]]
jobs += [('Kerr',2,m,'.48','-.097') for m in range(-2,3)]+[('Schw',2,0,'.48','-.097')]
if __name__=='__main__': run(int(sys.argv[1]))
