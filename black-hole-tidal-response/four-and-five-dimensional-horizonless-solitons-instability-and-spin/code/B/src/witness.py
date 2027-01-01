"""Exact rational and directed ball checks. No floats or decoded decimal inputs."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import platform
import flint
from flint import fmpq as Q, arb, ctx
from itertools import product
from math import prod
ctx.threads=1
def determinant(H):
    pairs=[H[i]*H[7-i] for i in range(4)]
    return (2*sum(v*v for v in pairs)-sum(pairs)**2
            +4*(H[0]*H[3]*H[5]*H[6]+H[1]*H[2]*H[4]*H[7]))
def run(bits):
    if bits:
        ctx.prec=bits
    def q(a,b=1):
        v=Q(a,b)
        return arb(v) if bits else v
    def equal(x,y):
        if not bits: assert x==y,(x,y)
        else:
            assert (x-y).contains(0) and (x-y).abs_upper()<arb(2)**(50-bits),(x,y)
    y=q(7,4)
    s=2*y/(y*y+1)
    c=(y*y-1)/(y*y+1)
    k=c/s
    P=s**3
    S=3*s-4*P
    C=4*c**3-3*c
    M=S/(2*P)
    J=M*S/(1-C)
    chi=J/M**2
    kap=-M*M/(J*J)
    for x,z in [(k,Q(33,56)),(M,Q(131,6272)),(J,Q(1,3584)),(chi,Q(10976,17161)),(kap,Q(-274576,49))]:
        equal(x,z)
        if bits: assert x.contains(z)
    assert (4-chi)**2<12 and 64*chi**2<27
    # General coefficient positivity after h=r-1, l=1-x^2.
    w={(4,0):q(1),(3,0):4+4*M,(2,1):q(2),(2,0):4+12*M+12*J*k,
       (1,1):4+4*M,(1,0):8*(M+3*J*k+J**2),(0,2):q(1),(0,1):4*(M+3*J*k+J**2)}
    ctc={}
    for (i,l),v in w.items():
        for offset,mult in [(0,2),(1,1)]:
            key=i+offset,l
            ctc[key]=ctc.get(key,q(0))+mult*v
    ctc[1,1]-=4*J**2
    assert len(w)==8 and len(ctc)==11
    assert all(v>0 for v in list(w.values())+list(ctc.values()))
    if not bits:
        for name,co in [('W',w),('CTC',ctc)]:
            print(name,' '.join('h^%d y^%d=%s'%(i,j,x) for (i,j),x in sorted(co.items())))
    def poly(coeff,h,l):
        return sum(v*h**i*l**j for (i,j),v in coeff.items())
    # Divide the tensor by the asymptotic phase cosine u so that all entries
    # are rational. v/u = S/(1-C), A/u=4M/(1-C), B/u=2v/u.
    t=S/(1-C)
    Au=4*M/(1-C)
    Bu=2*t
    equal(Au*Bu/(1+t*t),4*J)
    equal(Au*t/(1+t*t),2*J)
    equal(Bu,Au*P)
    n=0
    for h,x in product([q(0),q(1,1024),q(1,7),q(1),q(3),q(9)],
                       [q(i,16) for i in range(-16,17)]):
        r=1+h
        l=1-x*x
        G=r*r-x*x
        if h==0 and abs(x)==1: continue
        H=[[q(1),-t,q(-1),t][i.bit_count()]-Bu*k**(3-i.bit_count())/(r-x) for i in range(8)]
        H[0]+=Au/(r+x)
        W=-determinant(H)*G**2/(4*(1+t*t)**2)
        W2=(G+2*J*k+2*M*r)**2-(2*J/s+2*r*(M*c-J*s))**2-4*x*x*(M*s+J*c)**2
        equal(W,W2)
        equal(W,poly(w,h,l))
        test=W*(r+1)-4*J*J*l*h
        equal(test,poly(ctc,h,l))
        assert W>0 and test>0
        n+=1
    assert n==196
    print("precision",bits or "exact Q","M",M,"J",J,"chi",chi,"kappa",kap)
    print("positive coefficients 8+11, harmonic vs paired vs expanded and CTC points",n,"PASS")
    if bits:
        b=(4+arb(17).sqrt()).sqrt()
        best=2*b*(b*b-3)/(3*b*b-1)**2
        assert q(53472725,10**9)<best<q(53472726,10**9)
        print("kappa=1 ceiling",best)
        assert chi.rel_accuracy_bits()>=bits-25
        print("chi accuracy in bits",chi.rel_accuracy_bits())
if __name__=='__main__':
    print("arch",platform.machine(),"python",platform.python_version(),
          "python-flint",flint.__version__,"FLINT",flint.__FLINT_VERSION__,"threads",ctx.threads)
    for bits in (0,256,512):
        run(bits)
