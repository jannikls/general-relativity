"""Convolution kernels for z^8 times the pulled-back source."""
import gzip
from angular import *
from flint import acb_series
import math
def compose(a,w,E,p,et,b,L,q,projs):
    z=Poly([0,1])
    W=C(0,1)*w
    A=C(0,a)
    J=((1+b)*W-A)/b
    h=1-z
    r=1+b-(1-b)*z
    U=z*(W+(2*W-1)*h*(1/(2*b)))-(1+z)*h*(1/b)-J*h**2*(1/(2*b))
    D=z*h**2*(1/(2*b))
    # p, p_x, q, q_x
    t=Poly([v*(-1)**k for k,v in enumerate(p.coeffs())])
    ang=[p,p.derivative(),t,t.derivative()]
    ap=[A**k for k in range(25)]
    wp=[W**k for k in range(9)]
    ep=[E**k for k in range(5)]
    # polynomial bounds on real x and the Bernstein ellipse rho=2
    ell=R(5)/4
    xnodes,weights=zip(*(R.legendre_p_root(q,k,weight=True) for k in range(q)))
    X=Mat([[2*R.pi()*h*v(x) for x,h in zip(xnodes,weights)] for v,*_ in projs])
    pn=[bound(v,ell) for v,*_ in projs]
    ctx.cap=L
    deep=len(projs)==62
    if deep:ctx.threads=1
    out=[]
    major=[R(0)]*3
    for mix,name in enumerate(['direct.txt','mixed.txt']):
        g=3*mix
        keys={}
        with open(name,'rt') as f:
            for line in f:
                i,j,d,k,l,*co=map(int,line.split())
                v=sum(n*ap[o]*wp[m]*ep[s] for o,m,s,n in zip(*[iter(co)]*4))
                keys.setdefault((i,j,d,k),Poly([]))[l]=v
        # exact numerator separated in r and x
        den=(2*b)**13 * 2**(6+mix)
        R0=1+R('.88' if deep else '.65')*b
        scale=[R(1),R(1),R0]
        real=1+b
        def invnorm(gap,u):
            check(gap>0,'pole radius')
            return gap**(-7-g)*(1+(7+g)*u/gap)
        realgap=((real**2+a*a).sqrt()-((1-b)**2+a*a).sqrt()).lower()
        D0=invnorm(realgap,2)
        D1=invnorm(b*4/26,R('3.25'))
        D2=invnorm(realgap-(R0-1)*((1-b)**2+a*a).sqrt(),2*R0)
        def zn(poly,s):
            return sum((i+1)*mag(v)*s**i for i,v in enumerate(poly.coeffs()))
        mon=[r**k*h**(20+g-k) for k in range(21+g)]
        ev=[{}, {}, {}]
        for (i,j,d,k),poly in keys.items():
            B=poly*(1/den)
            val=B*ang[i]*ang[j]
            err=bound(B)*et*(bound(ang[i])+bound(ang[j])+et)
            v,e=ev[d].get(k,(Poly([]),R(0)))
            ev[d][k]=v+val,e+err
        # An acb matrix product maps the x samples into z coefficients.
        groups=[(d,k,v,e) for d,row in enumerate(ev) for k,(v,e) in row.items()]
        vals=Mat([v.evaluate(list(xnodes),algorithm='iter') for d,k,v,e in groups])
        inv=[]
        for x in xnodes:
            P=(r-A*x*h)**7*(r+A*x*h)**g
            if deep:
                # The inverse of a product of ten nearly repeated factors is
                # ill-conditioned under generic series inversion. Use each
                # binomial coefficient separately with binary powers.
                def pole(u,n):
                    c=1+b+u
                    ratio=(1-b+u)/c
                    powers=[C(1)]
                    v=ratio
                    while len(powers)<L:
                        powers.extend([z*v for z in powers[:L-len(powers)]])
                        v=v*v
                    return Poly([x*math.comb(k+n-1,n-1) for k,x in enumerate(powers)])*(1/c**n)
                inv.append((pole(-A*x,7)*(pole(A*x,3) if g else 1)).truncate(L))
            else:
                inv.append(Poly((1/acb_series(P.coeffs())).coeffs()))
        channel=[]
        for j in range(3):
            polys=[]
            M0=M1=M2=delta=R(0)
            for d,k,v,e in groups:
                Z=mon[k]*z**(2-d)*math.comb(d,j)*U**max(d-j,0)*D**j
                polys.append(Z)
                n=zn(Z,1)
                M0+=n*bound(v)
                M1+=n*bound(v,ell)
                M2+=zn(Z,R0)*bound(v)
                delta+=n*e
            P=Mat([[f[l] for f in polys] for l in range(32)])*vals
            # Include every coefficient of each numerator.
            check(max(f.degree() for f in polys)<32,'z degree')
            F=Mat([((Poly(row)*d).truncate(L).coeffs()+[C(0)]*L)[:L] for row,d in zip(P.transpose().tolist(),inv)])
            proj=X*F
            mreal=plus((M0+delta)*D0)
            major[j]+=4*mreal
            err=[]
            for k,(_,ek,_,_) in enumerate(projs):
                quad=16*R.pi()*2*pn[k]*M1*D1*R(2)**(-2*q)
                rem=4*ek*mreal+8*delta*D0+8*M2*D2*R0**(-L)
                err.append(plus(quad+rem))
            channel.append((proj,err))
        out.append(channel)
    ctx.threads=1
    return out,major
