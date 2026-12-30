"""Rational subdivision for MIDDLE.md."""
from fractions import Fraction as Q
from math import factorial

def require(test, name):
    if not test:
        raise ArithmeticError(name)

N=Q(5400)
def covers(d0,d1,t0,t1,b0,b1):
    require(d0<d1 and t0<t1 and b0<b1, "order")
    if max(b0,-b1,0)**2 + d0*d0 > 1:
        return True
    if t0>=Q(2,5) and b1 < 2*(1+d0)*(t0-Q(".001")):
        return True
    v2=max(1-2*max(b1*t0,b1*t1), max(0,b0-(1-d0*d0)*t1)**2/(1-d0*d0))
    k=max(4*t0,2*max(2*t0-b1,b0-2*t1)/d1)
    target=(k-Q(".01"))**2*v2
    q=max(abs(t0*(2-d1*d1/2)-b1), abs(t1*(2-d0*d0/2)-b0))
    for raw in ('2','3','1.5','1.25','1','.85','2.5','4','6','8','12','16'):
        u=Q(raw)
        B=(u-d1*d1/u)/2
        y=d1*d1/u
        z=q*q+t1**2*(u*u+u**4/16+y*y+y**4/16)+d1*d1/(4*N*N)
        if z*z < target*B**4:
            return True
    return False

def split(d0,d1,t0,t1,b0,b1,depth=0):
    if covers(d0,d1,t0,t1,b0,b1):
        return 1
    require(depth<50,"subdivision depth")
    x=max(d1-d0,(t1-t0)*5,b1-b0)
    if x==d1-d0:
        m=(d0+d1)/2
        return sum(split(l,r,t0,t1,b0,b1,depth+1) for l,r in [(d0,m),(m,d1)])
    if x==b1-b0:
        m=(b0+b1)/2
        return sum(split(d0,d1,t0,t1,l,r,depth+1) for l,r in [(b0,m),(m,b1)])
    m=(t0+t1)/2
    return sum(split(d0,d1,l,r,b0,b1,depth+1) for l,r in [(t0,m),(m,t1)])

def check():
    t=Q(".44")
    require(Q(".99")/(2*(1+Q(".14")))+Q(".001")<t, "superradiant coverage")
    require(1-2*Q(".89")*t>Q(".2") and (Q(".89")-t)**2>Q(".2"), "nu")
    e=1-Q(1,4*N*N)
    require(-12*Q(".14")*e+1440/N**2<0 and
            -12*e+24*t+1440/N**2<0, "H concavity")
    require(Q(".63")*e>24*4/N**2 and
            Q(".14")*(Q(".2")-1/(4*N*N))>2*Q("1.715")*Q(".001"), "H signs")
    # Positive Taylor terms with successive ratios controlled by x.
    def upper(x,parity,step):
        return (sum(x**j/factorial(j) for j in range(parity,10,step))
                + x**10/factorial(10)/(1-x))
    delta=Q(".07")
    b=Q(".215")
    require(upper(delta,0,1)<Q("1.073") and
            upper(Q(".34"),1,2)<Q(".35") and
            upper(Q(".34"),0,2)<Q("1.06") and
            upper(Q(".27"),0,2)<Q("1.037"),"exterior hyperbolic functions")
    r0=Q("1.76")
    require(1+Q(".715")*Q("1.06") < r0 and
            2*Q("1.715")*Q(".001")/Q(".028")+2*t*r0*Q(".17")<Q(".388") and
            2*t*r0*Q(".037")/Q(".20")<Q(".388"), "near barrier")
    require(t<Q(".664")**2 and 2*Q(".664")*Q("1.073")*delta*Q("1.75")<Q(".388"),
            "far barrier")
    require(Q(".2")-Q(".388")**2-1/(4*Q(".2")**2*N**2)>b*b and
            (40*Q("1.073")**2+1)/Q(".028")<2000, "barrier height and M")
    require(2*b*delta>Q(".03") and b*N/2>8 and
            2000*(16+36*(Q("1.44")/b)**2)/Q(".88") < 4000000,
            "barrier constants")
    require(2*(t+1)*4000000/2**162<Q(1,5), "normalization")
    require(4+2*t/Q(".001")<1000, "positive q")
    require((1+t*t+4*t/100+Q(3,100))/100**2<Q(1,40)**2/2,
            "anchor potential")
    require(1000**2*2*(40/N)**2<11**2, "anchor value")
    u=Q(".85")
    require((u-Q(".715"))**2/(2*u)>Q(".01") and
            (u-Q(".51")/u)/2>=Q(".125") and
            (1+Q(".51")/u**2)/(2*(1-Q(".51")/u**2))<4, "ellipse endpoint")
    require(sum(Q(10)**i/factorial(i) for i in range(13))>10000 and
            100+10*(1+1/Q(".14"))<200, "length")
    require((10**12/N**2+(Q("1.44")*210000)**2)/Q(".88") < 2*10**11,
            "center energy")
    require(4*Q("3.14")*(1+Q(".715"))/Q(".715")*Q(".001")>Q(".03"),
            "thermal decay")
    require((2*Q("1.78")+Q(".4")/N)*(2*Q(".94")+Q(".1")/N)<8,
            "current conversion")
    require(2*(1+t*t+1/N**2)<3 and 3*t*2*10**15/40<10**14,
            "angular integration")
    def exp_down(x):
        return sum((x/256)**i/factorial(i) for i in range(11))**256
    n0=N+Q(1,2)
    k=Q(".03")
    ratio=(1+1/n0)**6/exp_down(k)
    require(ratio<1,"ratio")
    require(10**14*n0**6/exp_down(n0*k)/(1-ratio)<Q(5,10**33), "sum")

    for t0,t1 in [(Q(1,40),Q(2,5)),(Q(2,5),Q(".44"))]:
        print(t0,t1,split(Q(".14"),Q(".715"),t0,t1,Q(-1),Q(1)))
    # Remaining wedge and the counterexample to the ellipse criterion.
    require(exp_down(Q(10)) > Q(3,2)*N and (31+4*10)/N < Q(".014") and
            Q(".685")*(Q("1.5")-Q(".014")) > 1, "residual t")
    require((1-Q(".9")*Q(".6"))**2 + Q(".54")/N < Q(".6")**2 and
            Q(".436")**2 > 1-Q(".9")**2 > Q(".435")**2 and
            Q(".9")/(2*(1-Q(".435")))*(1-1/(2*N)) > Q(".6") and
            Q(".9")/(2*(1+Q(".435"))) < Q(".599"), "ellipse obstruction")
    print("PASS rational inequalities for intermediate region")

if __name__=="__main__":
    check()
