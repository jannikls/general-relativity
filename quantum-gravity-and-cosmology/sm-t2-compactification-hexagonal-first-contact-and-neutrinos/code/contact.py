"""Every supercritical mass has a descending, strictly shape-minimal hexagonal zero."""
import kernels as a
from kernels import R
def contact(tag,o,n,U,B,L=None):
    if L is None: L=a.lam
    q=[x/(4*a.pi) for x in a.spec(tag,o)]
    rho=L if n==4 else U
    W=sum(n*(-(x+(U**2/(4*a.pi) if n==4 else 0))*B).exp() for x in q)-4
    assert W>0
    base=4*a.kernel(R(0),"H")[0]
    accepted=[]
    def cover(l,h,depth=0):
        # z0 decreases. Each offset increases. Bound separately.
        z=(sum(n*(-x*h).exp() for x in q)/4).log()
        assert z>0
        v=2*rho*h*h-base
        for x in q: v+=n*a.kernel(z+x*l,"H")[0]
        if v<0:
            accepted.append(v.upper())
            return
        assert depth<24,(tag,o,n,l,h,v)
        t=((l+h)/2).mid()
        cover(l,t,depth+1)
        cover(t,h,depth+1)
    cover(R(0),B.upper())
    print("CONTACT",tag,o,n,"L",rho.str(10),"boxes",len(accepted),"Gmax upper",max(accepted).str(10),flush=True)

def extras():
    import twists
    p=a.pi
    H=R("68170")*R("6.582119569e-13")/R("3.0856775814913673e22")
    desi=3*H**2*(1-R(".3027"))/(8*p*R("6.70883e-63"))
    for tag,base in (("60",a.lam),("61",a.lam),("70",a.lam),("70",desi),
                     ("71",desi),("lo",desi),("hi",desi)):
        for o in ("NO","IO"):
            for n in (4,2):
                contact(tag,o,n,*a.solve(tag,o,"H",n,base),base)
    for x in (R(11)/16,R(2)):
        base=a.lam*(R("1.65")*x.log()-R("2.4")*(x-1)).exp()
        for o in ("NO","IO"):
            contact("60",o,4,*a.solve("60",o,"H",4,base),base)
    # ALL nonzero characters at two test sites, using only the shortest shell
    for o,m,t in (("NO",R(4),R(".1")),("IO",R(1),R(".028"))):
        off=a.spec("60",o)
        ref=a.evaluate("H",off,4,t,m,a.lam)[0]
        amp=R(0)
        for q in off:
            z=((m*m+q)*t/a.rt).sqrt()
            amp+=2*z*z*z.bessel_k(2)*a.rt**2/a.pi**2
        for n in twists.orders:
            v=ref-4*(1-(2*a.pi/n).cos())*amp
            assert v<0
            print("ALL-CHARACTERS site",o,n,"upper G",v.str(10),flush=True)
    print("EXTRAS PASSED",a.ctx.prec)

if __name__=="__main__":
    import sys
    a.setup(int(sys.argv[1]))
    extras()
