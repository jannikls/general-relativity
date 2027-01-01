"""One serial calculation per precision. Command line: python -B run.py 256."""
import sys
import kernels as a
import domain
import twists
from kernels import R
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
bits=int(sys.argv[1])
assert bits in (256,512)
a.setup(bits)
pi=a.pi
GN=R("6.70883e-63")
GF=R("1.1663785e-29")
M2=1/(8*pi*GN)
me=R("510998950.69")
alpha=1/R("137.035999177")
H=R("68170")*R("6.582119569e-13")/R("3.0856775814913673e22")
desi=3*M2*H**2*(1-R(".3027"))
print("DR2 flat without radiation",desi.str(24),"H(meV)",H.str(16))

def tails():
    # r^2 in [j,j+1), omitted shells j>=52. 100(j+1) modes per shell suffices.
    q=(-pi).exp()
    lattice=200*q**52*(53/(1-q)+q/(1-q)**2)
    series=10000*R(70)**a.N/R(factorial(a.N))
    print("TAIL lattice",lattice.str(8),"series",series.str(8),"budget 1e-54")
    assert lattice+series<R("1e-54")
    assert a.LIM==52 and a.N==408
    Js=a.kernel(R(0),"S")[0]
    Jh=a.kernel(R(0),"H")[0]
    Jq=a.kernel(R(0),"Q")[0]
    h3=R(3)
    # Eisenstein integers and Gaussian integers
    Jhex=6*a.rt**2*R(2).zeta()*(R(2).zeta(h3/9)-R(2).zeta(2*h3/9))/(9*pi**2)
    Jsq=4*R(2).zeta()*(R(2).zeta(R(1)/4)-R(2).zeta(R(3)/4))/(16*pi**2)
    assert Js.overlaps(pi**2/45) and Jh.overlaps(Jhex) and Jq.overlaps(Jsq)
    print("EPSTEIN",Js.str(18),Jh.str(18),Jq.str(18))
    # A=400, m_light>=1, max per-mode fermion kernel 4 exp(-20/sqrt(2))
    bound=48*(-20/R(2).sqrt()).exp()*Jq-4*(Jq-Jh)
    assert bound<0
    print("COUNTEREXAMPLE upper G(square)-G(hex)",bound.str(14))

def scales(label,B,m):
    weak=GF/B
    grav=GN/B
    eh=22*pi**4*alpha**2/(30375*me**4*B**4*a.lam)
    yuk=2*(m/R("246220000000000"))**2/(16*pi**2)
    print("POWER",label,"weak",weak.str(7),"gravity",grav.str(7),"EH/Lambda",eh.str(7),
          "Yukawa",yuk.str(7),"me*sqrtB",(me*B.sqrt()).str(7))
    assert grav<R("1e-26") and eh<R("1e-26") and yuk<R("1e-26")
    return weak

def direct_io(B,L):
    # Independent K2 sum at the IO Majorana turning point. Exact massless sector.
    B=B.mid()  # fixed near-critical size, no B interval in the direct sum
    S=R(0)
    N=80
    memo={}
    for p in range(-N,N+1):
        for q in range(-N,N+1):
            n=p*p+p*q+q*q
            if 0<n<=3000:
                if n not in memo: memo[n]=one(n,B)
                S+=memo[n]
    J=a.kernel(R(0),"H")[0]
    z=(R("2409.1")*B*3001/a.rt).sqrt()
    tail=4*J*( -R(".9")*z ).exp()/R(".19")**2
    v=2*B**2*L-2*J+S
    print("BESSEL DIRECT IO H Gpartial",v.str(8),"tail",tail.str(8),"error in density",
          ((v.abs_upper()+tail)/(2*B**2)).str(7))
    assert v.abs_upper()+tail<R("1e-36") and tail<R("1e-40")
def one(n,B):
    r=n/a.rt
    total=R(0)
    for m2 in a.spec("60","IO")[1:]:
        z=(B*r*m2).sqrt()
        x=z.mid()
        # |(z^2 K_2)'| = z^2 K_1 <= z.
        total+=(x*x*x.bessel_k(2)+R(0,(z.upper()*z.rad()).upper()))/(pi*r)**2
    return total

def peak(w0,wa):
    k=-3*(1+w0+wa)
    t=-k/(3*wa)
    def rho(x):
        return (k*x.log()+3*wa*(x-1)).exp()
    print("CPL",w0.str(5),wa.str(5),"apeak",t.str(19),"zpeak",(1/t-1).str(14),
          "peak",rho(t).str(24),"future",rho(R(2)).str(14))
    assert k>0 and wa<0 and rho(t)<R("1.15")
    return rho(t),rho(R(2))

def suite():
    tails()
    baseline={}
    for tag,base in (("60",a.lam),("61",a.lam),("70",a.lam),("70",desi),
                     ("71",desi),("lo",desi),("hi",desi)):
        for o in ("NO","IO"):
            for n in (4,2):
                for shape in ("S","H"):
                    P,B=a.solve(tag,o,shape,n,base)
                    if shape=="H": domain.check(tag,o,n,P,B,base)
                    if tag=="60":
                        if n==4: baseline[o,shape]=P
                        if shape=="H" and n==2:
                            assert P/a.lam>(55 if o=="NO" else 1930)
                            if o=="IO": direct_io(B,P)
                        if shape=="S":
                            m=P if n==4 else R(0)
                            if n==4 and o=="NO":
                                diff=sum((m*m+x).sqrt() for x in a.spec("60","NO"))-R("70.1039674565767673592316790790")
                                print("Circle NO sum minus earlier estimate",diff.str(9))
                                assert diff>0
                            weak=scales(o+str(n),B,(m*m+a.spec(tag,o)[-1]).sqrt())
                            assert weak<R("1e-26")
                        if shape=="H" and n==2 and o=="IO":
                            scales("H-IO2-size-proxy",B,R(50))
    mx,future=peak(R("-.75"),R("-.8"))
    assert mx>R("1.14")
    peak(R("-.752"),R("-.86"))
    for name,q in (("peak",mx),("a=2",future)):
        for o in ("NO","IO"):
            for s in ("S","H"):
                P,B=a.solve("60",o,s,4,a.lam*q)
                if s=="H": domain.check("60",o,4,P,B,a.lam*q)
                ratio=P/baseline[o,s]
                print("SHIFT",name,o,s,ratio.str(16))
                if name=="peak": assert ratio<R("1.14")
                else: assert ratio<R(".86")
    twists.test()
    print("ALL ASSERTIONS PASSED",bits,flush=True)
suite()
