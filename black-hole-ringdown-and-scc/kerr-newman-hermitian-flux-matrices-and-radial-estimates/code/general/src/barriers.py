"""Second Arb check. Read outwards-rounded spectral records. Test the compact
determinant and bracket both simple turning points with strict endpoint signs."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from spectrum import *
from pathlib import Path
def compact(a,Q,m,w,l,r,cc):
    p=1/(2*Q)
    t=2*Q**2*w/(1-Q**2)
    u=2*Q*w*(r-Q**2)/(1-Q**2)
    x=r-1
    v=w*(r**2+a**2)-a*m
    d=r*r-2*r+a*a+Q*Q
    X=(-8*v*(v*v+x*x)+4*d*((l*l+u*u-9*p*p+2)*v+2*p*u*x-3*t*v*v-t*x*x)
       +d*d*t*(l*l+u*u-19*p*p-2*p*l-6*t*v+4)-d**3*t**3)
    Y=(4*d*v*((3*p-l)*v-u*x)+d**2*((3*p-l)*(9*p*p-l*l-2)
       +(10*p-2*l)*t*v+(l-p)*u*u)+d**3*(p-l)*t*t)
    Z=(4*d*v*((3*p-l)*x+u*v)+d**2*((3*p*p+2*p*l-l*l+2*t*v-u*u-2)*u+4*p*t*x)
       +d**3*t*t*u)
    T=d*d*(-2*v*((3*p-l)**2+u*u)+d*t*(l*l+u*u-3*p*p-2*p*l)-d*d*t*t*t)
    test=Y**2+Z**2-X*T
    ref=8*cc*d**4
    assert (test-ref).contains(0) and test>0 and ref>0
    return ((test-ref)/ref).abs_upper()
def check(bits):
    setup(bits)
    count=both=sync=extreme=0
    t=time.monotonic()
    worst=R(0)
    with open(f'evidence/spectrum{bits}.dat') as src, open(f'roots{bits}.dat','x') as out:
        next(src)
        print("100a 100Q m pct slot r_in_lo r_in_hi r_out_lo r_out_hi",file=out)
        for line in src:
            ap,qp,m,pct,slot,ls,*_=line.split()
            l=R(ls)
            a,Q,m,pct=R(ap)/100,R(qp)/100,int(m),int(pct)
            s=(1-a*a-Q*Q).sqrt()
            rp=1+s
            w=pct*a*m/(100*(rp*rp+a*a))
            K,N,c=constants(Q,l,a*w,m,w)
            worst=max(worst,compact(a,Q,m,w,l,R(3),c))
            count+=1
            if not (0<pct<=100): continue
            assert K>l*l and N>0 and c>0
            def values(r):
                d=(r-rp)*(r-1+s)
                v=w*(r*r+a*a)-a*m
                F=v*v-K*d
                S=(r-1)*v-2*r*w*d
                assert r>rp and w*S<0
                return F,d,v
            def potential(r): return values(r)[0]
            if pct==100:
                assert potential(rp+R(2)**(-30))<0
                assert -2*K*s<0
                sync+=1
                continue
            re=(a*m/w-a*a).sqrt()
            F,d,v=values(re)
            assert v.contains(0) and F<0 and re>rp
            left=rp+(re-rp)/2
            for j in range(180):
                if potential(left)>0: break
                left=rp+(left-rp)/2
            right=2*re
            for j in range(180):
                if potential(right)>0: break
                right*=2
            def side(r,sign):
                F,d,v=values(r)
                assert F>0 and sign*w*v>0
                area=r*r+a*a
                R0=F/(w*w*area**2)
                b=sign*(area*(4*r*w*v-2*(r-1)*K)-4*r*F)/(w*w*area**3)
                h=b/(2*(1+R0))
                assert h>0 and b-h*R0>0
            side(left,-1)
            side(right,1)
            def bracket(lo,hi,sign):
                lo=lo.mid()
                hi=hi.mid()
                for _ in range(42):
                    mid=(lo+hi)/2
                    f=sign*potential(mid)
                    if f>0: lo=mid
                    elif f<0: hi=mid
                    else: break
                # Outward rounding of printed endpoints checked afresh.
                aa,bb=lo.str(35,radius=False),hi.str(35,radius=False)
                lo,hi=R(aa),R(bb)
                assert lo<hi and hi-lo<R('1e-8')*hi
                assert sign*potential(lo)>0 and sign*potential(hi)<0
                return aa,bb
            i,j=bracket(left,re,1)
            k,o=bracket(re,right,-1)
            assert R(j)<re and re<R(k)
            print(ap,qp,m,pct,slot,i,j,k,o,file=out)
            both+=1
    print("det checks",count,"max relative enclosure with rounded eigenvalue balls",worst)
    print("strict pairs",both,"threshold one-sided tests",sync)
    assert (count,both,sync)==(5040,2352,336)
    # Independent near-extremal stress cases. lambda=0 tests the lower
    # bound for K without any angular lower bound. No claim about its spectrum.
    for j in (4,20,48,72):
        s=R(2)**(-j)
        for charge in (R(1)/8,R(7)/8):
            for sign in (-1,1):
                Q=charge*sign
                a=sign*(1-Q*Q-s*s).sqrt()
                rp=1+s
                for m in (-113,-2,-1,1,2,113):
                    for f in (R(2)**(-20),R(1)/2,1-R(2)**(-45),R(1)):
                        w=f*m*a/(rp**2+a**2)
                        K=constants(Q,R(0),a*w,m,w)[0]
                        assert K>0
                        if f<1:
                            re=(a*m/w-a*a).sqrt()
                            assert re>rp and K*(re-rp)*(re-1+s)>(w*(re**2+a**2)-a*m)**2
                        else: assert (w*(rp**2+a**2)-a*m).contains(0) and -2*s*K<0
                        for h in (R(2)**(-30),R(1),R(64)):
                            r=rp+h
                            v=w*(r**2+a**2)-a*m
                            assert w*((r-1)*v-2*r*w*h*(2*s+h))<0
                        extreme+=1
    print("PASS",extreme,"extra cases through sqrt(kappa)=2^-72. seconds",time.monotonic()-t)
    print("rss_native",resource.getrusage(0).ru_maxrss)
if __name__=="__main__": check(int(sys.argv[1]))
