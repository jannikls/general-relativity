"""Ball-arithmetic eikonal and full equatorial scattering phases, M=E=1."""
from verify import require
import flint,json,sys
from flint import arb as R,acb as C,ctx
require(sys.argv[1:] in (['256'],['512']), 'precision');ctx.prec=int(sys.argv[1]);ctx.threads=1
def fmt(x):return x.str(ctx.prec*3//10)
def roots():
    out=[]
    for j in [1,-1]:
        rho=(15+j*2*R(2).sqrt())/7
        a=((141-j*68*R(2).sqrt())/343).sqrt()
        require((7*rho*rho-30*rho+31).contains(0), 'balls.py:11')
        require(a.overlaps(rho.sqrt()*(3-rho)/2), 'balls.py:12')
        require(a.rel_accuracy_bits()>ctx.prec-10, 'balls.py:13')
        out.append(dict(rho=fmt(rho),chi=fmt(a),chi_sq=fmt(a*a)))
    return out
def integral(n,beta):
    # outer scattering branch. Factor out r(r-r0)(r-inner_root)(r-negative_root)
    h=R(10)**(-n);a=1-h;b=2+beta*h.sqrt()
    K=(b-a)**2;p=(b*b-a*a)/3
    theta=(-K/p**R('1.5')).acos()/3
    r=[2*p.sqrt()*(theta-j*2*R.pi()/3).cos() for j in (0,1,2)]
    r0,inner_root,negative_root=r
    require(r0>inner_root and inner_root>1+(1-a*a).sqrt() and negative_root<0, 'balls.py:23')
    require(all((u**3-3*p*u+2*K).contains(0) for u in r), 'balls.py:24')
    def f(t,analytic):
        x=(1-t*t)/r0
        den=((r0-inner_root)+inner_root*t*t).sqrt(analytic=analytic)*((r0-negative_root)+negative_root*t*t).sqrt(analytic=analytic)
        # Re part is C^3 and Im part is the unit quartic eigenvalue.
        z=(1+2*a*(a-b)*x*x)*(7-15*x)-(1-x)
        return 4*(90*K*x**5*z+C(0,576)*K*K*x**8)/den
    tol=R(2)**(-min(ctx.prec//2,180))
    lo=R(0);hi=(r0-inner_root).sqrt();v=C(0)
    while True:
        if hi>1:hi=R(1)
        v+=C.integral(f,lo,hi,rel_tol=tol,abs_tol=tol,eval_limit=50000)
        if hi==1:break
        lo=hi;hi*=2
    require(v.is_finite() and min(v.real.rel_accuracy_bits(),v.imag.rel_accuracy_bits())>85, (n,v))
    return v
def check():
    target=C(240,192)*R(3).sqrt()
    results=[]
    for beta in (3,5):
        old=None
        for n in (12,16,24,28):
            v=integral(n,beta)
            res=dict(beta=beta,n=n,cubic=fmt(v.real),quartic=fmt(v.imag))
            if old:
                slope=(v-old)/((n-last)*R(10).log())
                res.update(cubic_slope=fmt(slope.real),quartic_slope=fmt(slope.imag),distance=fmt(abs(slope-target)))
                if n==28:require(abs(slope-target)<R('1e-6'), 'balls.py:51')
            old=v;last=n;results.append(res)
    return results
def rings():
    out=[]
    for a0 in ['0','.263','.5','.7','.835','.845','.853','.854','.95','.99','.9999999']:
        a=R(a0)
        rho=2+2*((-a).acos()*2/3).cos()
        p=7*rho*rho-30*rho+31
        B=rho.sqrt()*(rho+3)/2
        W=rho**2+2*a*a-2*a*B
        Z=(W/rho**2*(7-15/rho)-(1-1/rho))/rho**7
        require((Z-p/rho**8).contains(0), 'balls.py:63')
        out.append(dict(a=a0,rho=fmt(rho),cubic=fmt(30*R(3).sqrt()*p/rho**4),quartic=fmt(192*R(3).sqrt()/rho**3)))
    return out
j=dict(bits=ctx.prec,flint=flint.__version__,roots=roots(),rings=rings(),phases=check())
json.dump(j,open('arb%d.json'%ctx.prec,'w'),indent=2)
print(j['roots'],j['phases'][-1])
