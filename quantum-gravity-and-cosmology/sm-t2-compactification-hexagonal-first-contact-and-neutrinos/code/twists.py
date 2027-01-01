"""Abel bounds for circle twists and shifted Poisson samples on T2."""
import kernels as a
from kernels import R
from math import gcd

orders=(2,3,4,6,8,10,16)
def classes():
    for N in orders:
        for j in range(1,N//2+1):
            r=R(j)/N
            uv=12*(1-30*r**2*(1-r)**2)-4
            if 4*j>=N:
                assert uv<0
                print("CLASS",N,j,"negative theta sum",uv.str(8))
            else:
                s=R(0)
                for k in range(1,201):
                    s+=(2*a.pi*r*k).cos()/k**2
                    assert s>0
                assert s>R(1)/200
                assert (uv>0)==(6*j<=N)
                print("CLASS",N,j,"Abel lower for k>=200",(s-R(1)/200).str(6),"UV",uv.str(7))

def evaltw(N,o,m,t,tag="60"):
    return a.evaluate(("S",1,N),a.spec(tag,o),4,t,m,a.lam)
def witness(N,o):
    m=R(0)
    # Strictly negative G at a rational B suffices.
    for j in range(1,101):
        t=R(j)/1000
        v=evaltw(N,o,m,t)[0]
        if v<0:
            print("TWIST witness",N,o,"B",t.str(5),"G",v.str(9))
            return
    raise AssertionError((N,o))
def twisted_root(N):
    m=R({8:"4.08",10:"5.86",16:"7.1"}[N])
    t=R("0.06")
    for j in range(16):
        v,g,h,r,s,*_=evaltw(N,"NO",m,t)
        dm=(v*h-g*g)/(r*h-g*s)
        dt=(r*g-s*v)/(r*h-g*s)
        m,t=(m-dm).mid(),(t-dt).mid()
        if abs(dm)<R("1e-40"): break
    eps=R("1e-34")
    safe,bad=m-eps,m+eps
    v,g,*_=evaltw(N,"NO",safe,t)
    gap=v-g*g/(8*a.lam)
    neg=evaltw(N,"NO",bad,t)[0]
    assert gap>0 and neg<0 and t>R(".03")
    # convex for B >= .03, all masses at safe point
    u=(-safe*R(".03").sqrt()).exp()
    assert u*u/(1-u)<(2*a.pi/N).cos() and N>=8
    # monotone Casimir numerator, with Lambda term bounded from left
    def bound(lo,hi):
        check=evaltw(N,"NO",safe,hi)[0]-2*a.lam*(hi**2-lo**2)
        if check>0: return 1
        assert hi-lo>R("1e-10")
        mid=((lo+hi)/2).mid()
        return bound(lo,mid)+bound(mid,hi)
    parts=bound(R(0),R(".03"))
    print("TWIST threshold NO",N,"m",a.show(m+R(0,eps.abs_upper())),"Btest",a.show(t),
          "safe",gap.str(6),"bad",neg.str(6),"pieces",parts,flush=True)

def test():
    classes()
    for N in (6,8,10,16):
        witness(N,"IO")
        if N==6: witness(N,"NO")
        else: twisted_root(N)
    for N in orders:
        count=sum(gcd(gcd(i,j),N)==1 for i in range(N) for j in range(N))
        for o,m,t in (("NO",R(4),R(".1")),("IO",R(1),R(".028"))):
            off=a.spec("60",o)
            G=a.evaluate(("H",1,N),off,4,t,m,a.lam)[0]
            ref=a.evaluate("H",off,4,t,m,a.lam)[0]
            assert G<ref and G.is_finite()
            print("HEX-TWIST sample",N,"primitive pairs",count,o,"G",G.str(14),"periodic",ref.str(9),flush=True)

if __name__=="__main__":
    import sys
    a.setup(int(sys.argv[1]))
    test()
