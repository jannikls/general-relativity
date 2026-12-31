"""Rigorous endpoint and principal-symbol tests. No midpoint operations."""
import json, flint, resource
from flint import fmpq as R, arb, acb, ctx
ctx.threads=1
def rat(s):
    return R(*map(int,s.split('/')))
def trap(A,X):
    # cubic coefficients are exact rationals. Unique root in [2,3].
    def f(t): return t**3-3*t*t+(A+2*X)*t+A
    lo,hi=R(2),R(3)
    if not (f(lo)<0 and f(hi)>=0):
        raise AssertionError('f(lo)<0 and f(hi)>=0')
    for _ in range(ctx.prec-8):
        t=(lo+hi)/2
        if f(t)<0: lo=t
        else: hi=t
    if not (f(lo)<0 and f(hi)>=0):
        raise AssertionError('f(lo)<0 and f(hi)>=0')
    return arb(lo).union(arb(hi))
def check(v):
    if not (v.contains(0) and abs(v)<arb(2)**(40-ctx.prec)):
        raise AssertionError(v)
    return v.str(8)
rows=json.load(open("grid.json"))+[[132,'Kerr','9/10','0','1/10',0,0],
 [133,'Schwarzschild','0','0','1/10',0,0],[134,'Kerr','99/100','0','1/100',0,0]]
if not ([r[0] for r in rows]==list(range(135))):
    raise AssertionError('[r[0] for r in rows]==list(range(135))')
for bits in (256,512):
    ctx.prec=bits
    pi=arb.pi()
    for i,tag,aa,qq,ww,ll,m in rows:
        a0=rat(aa); X=rat(qq)**2 if qq else R(99,100)-a0*a0
        a=arb(a0); x=arb(X); w=arb(rat(ww)); l=arb(ll)
        D=1-x; s=(D-a*a).sqrt(); B=(1+s)**2+a*a; xi=(w*B-a*m)/s
        # Absolute normalization |T|=|Ain|=1 in separate basis channels.
        JH=w*s*(2*s/w**2)**2*abs(acb(2,-xi).gamma())**2*(pi*xi).exp()
        JI=16*D*w*abs(acb(0,-4*w).gamma())**2*(4*pi*w).exp()
        FH=8*s**3*xi*(1+xi*xi); FI=8*D*w**3
        t1=1-(-8*pi*w).exp(); t2=1-(-2*pi*xi).exp()
        direct=(JH/JI)/(FH/FI); target=t1/t2
        rec=dict(version=flint.__version__,bits=bits,i=i,
            endH=check(JH*w**3*t2/(pi*FH)-1),endI=check(JI*w**3*t1/(pi*FI)-1),
            transfer=check(direct/target-1),ratio=direct.str(55),target=target.str(55))
        if m==0:
            r=trap(a0*a0,X); S=r*r+a*a; d=r-x; De=S-2*r+x
            beta=2*x/D; b2=4*x/D**2; L=S+beta*De; nu2=a*a*b2+S*S/De
            skew=-3*(beta+2)*d/De+(2*(r-1)*L+(2*r+2*beta*(r-1))*De)/De**2-L*b2*d/(De*(b2*d*d+nu2))
            if not (De>0 and r>1+s and t1>0 and t2>0):
                raise AssertionError('De>0 and r>1+s and t1>0 and t2>0')
            rec.update(trap=r.str(40),skew=check(skew),orbit=check(2*r*De-(r-1)*S))
            if X:
                Q=x.sqrt(); k=2*a*w/D; z=Q*l; Y=z*z-x*x*k*k
                F=(z-arb(3)/2)*(z*z-arb(9)/4+2*x)+k*k*x*x*(arb(5)/2-2*x-z)
                G=x*k*(Y+(1-2*x)*z+3*x-arb(15)/4)
                N=(F-G)*(F+G)/x**3
                cc=2*x*w*w+N/8
                if not (N>0 and cc>0):
                    raise AssertionError('N>0 and cc>0')
                # Bound squared, plus exact reflected-flux coefficient per |Aout|².
                low=D*B*(s*s+w*w*B*B)/(x*w*w)
                gap=D*D*cc/(8*x*x*w**6)
                if not (low>0 and gap>0):
                    raise AssertionError('low>0 and gap>0')
                rec.update(N=N.str(36),W2_min=low.str(36),W2_gap_per_out2=gap.str(36))
        rec["rss"]=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print(json.dumps(rec),flush=True)
