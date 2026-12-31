"""Second enclosure of the new domain. Ordinary Taylor coefficients in log radius.
No access to target files. Python-flint shares Arb arithmetic with the submission."""
import itertools, sys
import flint
from flint import arb as A, arb_series as S, ctx
ctx.prec=int(sys.argv[1])
ctx.cap=3
ctx.threads=1
print('python-flint',flint.__version__,ctx)
def box(i,n): return A(A(2*i+1)/(2*n),A(1)/(2*n))
def sup(a): return a.abs_upper()
def jet(u,v,w): return S([u,v,w/2])
def margins(y,outer):
    z,D,c,k=y
    d=1-z
    q=1-D
    e=8/(3+(9+16*q).sqrt())
    w=c*z
    h=1-w
    # n = quadratic share of R divided by z. r = rho/z
    n=k*z
    r=((1+D+n*(2-q*z))/(1+D*z)).intersection(A(1.5,0.5))
    rho=r*z
    v=2*n+r*(1-rho)
    Rlog=jet(rho,z*v,0)
    ratio=jet(r,v-d*r,0)
    share=jet(n,n*(1+z-rho),0)
    # Taylor data from logistic equations
    Z=jet(z,z*d,z*d*(1-2*z))
    H=jet(h,-w*h,w*h*(w-h))
    ell=jet(c,c*(z-w),c*((z-w)**2+z*d-w*h))
    tilt=2*Z-1
    amp=1+(1-H)/32
    G=2*(1-Z)*(amp+1-Z)+tilt*(2-tilt)*ell*H/64
    alpha=(D-2-2*q*e)/4
    core=A(9)/4+2*Z+alpha*H+(3*q/4)*H*H
    cR=core+(2*share+ratio*(1-Rlog))/4-ratio*Rlog/16
    # Compute g_ss by Taylor expanding the normalized product z tau G / sqrt(R)
    t=rho-1 if outer else A(0)
    dt=z*v if outer else A(0)
    a=d+t-rho/2
    W=G*jet(1,a,a*a+dt-z*d-z*v/2)
    lag=rho*W[1]/4-W[2]
    if outer: lag-=sup(t)**2*(-G[0]).max(0).abs_upper()
    slope=z if outer else rho-d
    F=amp[0]
    f=tilt[0]*F
    mu=f*slope+2*z*d*d-tilt[0]**2*w*h/64
    charge=sup(mu*(e-h)-f*w*h)
    rest=sup(mu*cR[0]-f*cR[1]+lag)
    c1=4*sup(F*slope-tilt[0]*w*h/64)/3+sup(F)
    # All losses are subtracted before comparing on the unscaled L=128 reference.
    loss=2048*tilt[0]**2+256*(charge+4*sup(F)+8*z*d)+rest+32*c1*c1+A(28)/3+2*charge
    return [(16384*mu-loss-1024)/16384,4-2*z/3-z*d*(sup(cR[0])+22*sup(e-h))/4,
            10-sup(cR[0]),10-sup(core[0]),30-sup(core[1]),8-sup(G[0]),
            2-sup(alpha)-3*q/4,3-sup(alpha)-3*q/2,16-sup(d*core[0]+core[1]),16-2*sup(core[2])]
def walk(idx,dims,side,depth):
    global tests,leaves,deepest
    tests+=1
    vals=margins([box(i,n) for i,n in zip(idx,dims)],side)
    if all(v.is_finite() and v>0 for v in vals):
        leaves+=1
        deepest=max(deepest,depth)
        for j,v in enumerate(vals): low[j]=min(low[j],float(v.lower()))
    else:
        if depth>=12: raise ArithmeticError((idx,side,vals))
        j=(0,3,1,2)[depth%4]
        nxt=dims.copy()
        nxt[j]*=2
        for b in (0,1):
            ids=list(idx)
            ids[j]=idx[j]*2+b
            walk(ids,nxt,side,depth+1)
for side in (False,True):
    tests=leaves=deepest=0
    low=[100.]*10
    for idx in itertools.product(range(16 if side else 0,32),range(8),range(8),range(8)):
        walk(idx,[32,8,8,8],side,0)
    print('outer',side,'tested',tests,'accepted',leaves,'max depth',deepest,'minima (diagnostic)',low)
print('PASS independent enclosure')
