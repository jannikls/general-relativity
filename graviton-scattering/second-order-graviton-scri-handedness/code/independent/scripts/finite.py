"""Independent finite Green solver. No certified integration errors. No target code or inputs."""
from waves import A,C,I,P,Q,ctx,boundary,step
from derived import ee,bb
import sys,time,math,resource,json,flint
def lam(i):return i*(i+1)
def leg(l):
    x=P([0,1]); a=P([1]); b=x
    for j in range(2,l+1):a,b=b,((2*j-1)*x*b-(j-1)*a)*(A(1)/j)
    return b
def moment(z):
    p=z.integral()
    return p(1)-p(-1)
def coeffs(i,j,c):
    x=P([0,1]); p=1-x*x
    v=leg(i); h=p**2*leg(j).derivative().derivative()
    y=leg(c).derivative().derivative()
    den=moment(p**2*y*y)
    # Integrate the angular divergence by parts
    return tuple(moment(term)/den for term in (v*h*y,p*v.derivative()*h.derivative()*y,
        p*v.derivative().derivative()*h*y,-(p**2*y).derivative()*v.derivative().derivative()*h.derivative(),
        -(p**2*y).derivative()*v.derivative()*p*leg(j).derivative().derivative()))
def kernel(tag,i,j,c,w,W):
    a=-I*(w+W/2); b=I*(w-W/2); t=-I*W
    if tag in ('EE','BB'):
        ric=ee if tag=='EE' else bb
        def density(r,e,o,u):
            f=1-2/r
            return u[0]*ric(r,f,a,b,*e,*o)/f
        return density
    if tag=='EM':
        x,y,m=lam(i),lam(j),lam(c)
        aa=A(x)*(y+m-x)/2; cc=A(y)*(x+m-y)/2
        def density(r,e,o,u):
            z,zd=e;v,vd=o; q,qd=u
            f=1-2/r
            jt=cc*v*zd-aa*z*vd
            js=(cc*a-aa*b)*z*v
            return 4*((f*q+r*qd)*jt+t*r*q*js)/((m-2)*f*r*r)
        return density
    l,d,g,h,k=coeffs(i,j,c)
    n=lam(i)//2-1
    def density(r,e,o,u):
        z,zd=e;v,vd=o; q,qd=u
        f=1-2/r
        m=3/(n*r+3)
        V=2*f*(n*n*(n+1)*r**3+3*n*n*r**2+9*n*r+9)/(r**3*(n*r+3)**2)
        hh=-(a*m+V/(2*a))*z
        T,S=-f*zd/(2*a),f*z/2
        U,Ud=r*v,r*vd+f*v
        K=-m*f*z/r
        C0=l*K-g*z/r
        jt=(C0+l*m*zd)*b*U+l*hh*Ud+d*T*U/r**2
        js=(l*m*zd-C0)*Ud+l*hh*b*U+d*S*U/r**2
        jx=(k*(T*b*U+S*Ud)+((-r*V*z/2-2*f*K)*(d-(lam(j)-2)*l)+f*z*h/(2*r))*U)/r**2
        # Integral of P J ds by parts. Subtract the leading horizon primitive in solve().
        return ((qd+f*q/r)*js-q*(t*jt+jx))/(r*f)
    return density
def tort(r):return r+2*(r/2-1).log()
def asym(mode,dir,horizon,K):
    field,l,w=mode
    g,dg=boundary(field,l,-dir*w if horizon else dir*w,None,horizon,K,True)
    def val(r):
        u=2/r
        x=1-u if horizon else u
        g0=g(x)
        Dg=(1-u)*u*u*dg(x)/2
        return g0,dir*I*w*g0+(Dg if horizon else -Dg)
    return val
def mul(amp,e):return amp*e[0],amp*e[1]
def grid():
    g=[('GR',2,2,c,f) for f in (5,10,15,20,25,30,35,40,50,80) for c in (2,4)]
    g+=[('GR',3,3,c,45) for c in (2,4,6)]
    g+=[('GR',2,3,3,30),('GR',2,3,5,35),('EM',1,1,2,35),('EM',1,2,3,35),('EM',1,3,2,30)]
    return g+[(p,2,2,3,f) for f in (20,35,50) for p in ('EE','BB')]
def solve(case,exponent,regularize=True):
    tag,i,j,c,f=grid()[case]
    hi=ctx.prec==512
    w=A(f)/100; W=A(1)/10**exponent
    k1,k2=('Z','B') if tag=='GR' else (tag[0] if tag!='EE' else 'Z',)*2
    if tag=='EM':k1=k2='M'
    modes=[(k1,i,w+W/2),(k2,j,-w+W/2),('B',c,W)]
    F=kernel(tag,i,j,c,w,W)
    N,K,order=(104,69,19) if hi else (88,50,15)
    nodes=[((x+1)/2,y/2) for x,y in (A.legendre_p_root(order,k,weight=True) for k in range(order))]
    def gauss(l,h,fn):return h*sum(y*fn(l+h*x) for x,y in nodes)
    def poly(r,m,y):return step(*m,r,None,N,*y,series=True)
    near=[asym(m,-1,True,N) for m in modes]
    far=[{d:asym(m,d,False,K) for d in (-1,1)} for m in modes]
    def match(idx,r,y):
        wave=modes[idx][2]
        def wr(d):
            z,v=far[idx][d](r)
            return -d*(y[1]*z-y[0]*v)*(d*I*wave*tort(r)).exp()/(2*I*wave)
        return {-1:wr(1),1:wr(-1)}
    x0=A(1)/4
    # The *combined* radial source decays at the horizon, not the individual
    # currents. Our integrated-by-parts expression differs by +D(primitive).
    # Subtract its oscillatory leading term derivative within the panel. Add the upper endpoint value back.
    B0=C(0)
    if regularize:
        a,b=-I*modes[0][2],-I*modes[1][2]
        if tag=='GR':B0=b*coeffs(i,j,c)[2]/2
        if tag=='EM':
            x,y,m=lam(i),lam(j),lam(c)
            B0=(y*(x+m-y)*a-x*(y+m-x)*b)/(m-2)
    def nearFn(t):
        x=x0*t**7
        r=2+x
        return 7*x/t*(-2*I*W*tort(r)).exp()*(F(r,*(m(r) for m in near))+2*I*W*B0*r/x)
    val=sum(gauss(A(i)/4,A(1)/4,nearFn) for i in range(4))
    r=2+x0
    val+=B0*(-2*I*W*tort(r)).exp()
    data=[mul((-I*m[2]*tort(r)).exp(),q(r)) for q,m in zip(near,modes)]
    outer=A(math.ceil((36 if hi else 29)*100/f))
    def advance(r,rmax,w):
        h=A(math.floor(min(0.221*float(r-2),2.85/float(w))*65536))/65536
        return rmax-r if r+h>=rmax else h
    while r<outer:
        h=advance(r,outer,w)
        fun=[poly(r,m,y) for m,y in zip(modes,data)]
        val+=gauss(A(0),h,lambda t:F(r+t,*(m(t) for m in fun)))
        data=[m(h) for m in fun]
        r+=h
    am,bm=[match(i,r,data[i]) for i in (0,1)]
    dirs=(-1,1)
    # Use oblique rays (positive real drift) for oscillatory tails.
    for d in dirs:
        slope=(A(1)/3+d*I)/(2*w)
        y=data[2]
        for j0 in range(23 if hi else 18):
            r=outer+4*j0*slope
            m=poly(r,modes[2],y)
            def fast(t):
                z=r+t
                return (2*I*d*w*tort(z)).exp()*F(z,far[0][d](z),far[1][-d](z),m(t))
            val+=am[d]*bm[-d]*gauss(A(0),4*slope,fast)
            y=m(4*slope)
    end=A(37 if hi else 30)/W
    r=outer
    y=data[2]
    while r<end:
        h=advance(r,end,W)
        m=poly(r,modes[2],y)
        def pair(t):
            z=r+t
            q=m(t)
            phase=I*W*tort(z)
            return sum(am[d]*bm[d]*(d*phase).exp()*F(z,far[0][d](z),far[1][d](z),q) for d in dirs)
        val+=gauss(A(0),h,pair)
        y=m(h)
        r+=h
    cm=match(2,end,y)
    for d in dirs:
        def zero(t):
            z=end/t
            return z/t*F(z,far[0][d](z),far[1][d](z),far[2][-d](z))
        rest=cm[-d]*gauss(A(0),A(1),zero)
        slope=(A(1)/3+d*I)/(2*W)
        def high(z):
            return (2*I*d*W*tort(z)).exp()*F(z,*(m[d](z) for m in far))
        rest+=cm[d]*sum(gauss(end+4*j0*slope,4*slope,high) for j0 in range(23 if hi else 18))
        val+=am[d]*bm[d]*rest
    S=-val/(4*I*W*am[-1]*bm[-1]*cm[-1])
    return S
if __name__=='__main__':
    print('FLINT',flint.__version__,flint.__FLINT_VERSION__)
    t=time.monotonic()
    for prec in (256,512):
        ctx.prec=prec
        for k in list(map(int,sys.argv[1:])) or range(34):
            for n in (8,9,10):
                S=solve(k,n)
                print('GREEN',prec,k,n,json.dumps([S.real.str(38),S.imag.str(38)]),flush=True)
                assert S.is_finite() and S.real.rad()<A('1e-18') and S.imag.rad()<A('1e-18')
    print('elapsed',time.monotonic()-t,'ru_maxrss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
