"""Independent exact checks for DSZ (3.22)-(3.24), (5.3), (5.5) and the two resonances."""
import os, sys
os.environ["SYMPY_GROUND_TYPES"] = "python"
import sympy as s
if s.external.gmpy.GROUND_TYPES != "python":
    raise RuntimeError("Python integer backend required")
r,h,p,q,z,g0,g1,P2=s.symbols('r h p q z g0 g1 P2')
a=s.Rational(18,13)
alpha,beta=-s.Rational(1,2),s.Rational(1,6)
def check(test,tag):
    if not test:raise ArithmeticError(tag)
def zero(e,tag):check(s.cancel(e)==0,tag)
def calculate():
    # The paper coefficients multiplied by pi^2. No polynomial fits.
    A=(6*alpha+1)*r-6
    D=(6*beta-1)*r-6
    t1=-5*A*((18*alpha**2+9*alpha-2)*r**2-18*(8*alpha+1)*r+126)/6912
    t2=-5*A*((3*alpha+2)*r-3)*((6*alpha-1)*r-6)/6912
    l=-D*(beta*(6*beta-1)*r**2+(10-48*beta)*r+42)/2304
    m=-D*(beta*(54*beta**2-3*beta-1)*r**3+(270*beta**2+42*beta-35)*r**2-39*(18*beta+1)*r+378)/4608
    c4=(beta*r-1)*D**2*((9*beta+5)*r-9)/4608
    T=3*h-(3*alpha*r+r-3)*p
    S=(3*beta*r+r-3)**2*q+(3-(3*beta+2)*r)*p+2*h
    k=2*r*c4
    for i,(u,v) in enumerate(zip((t1,2*r*t2,l,m,k,T,S),
        (5*(r+3)*(63+r*(27-r))/1728,5*r*(r+3)*(6-r)*(2*r+3)/1728,
         (21+r)/192,(756-r*(312+41*r))/1536,r*(r-6)*(13*r-18)/768,
         3*h+(3+r/2)*p,2*h+(3-5*r/2)*p+9*(r-2)**2*q/4))):zero(u-v,i)
    U=t1*p-2*r*t2*q
    N=l*p+m*q-(4*h-2*r*p-U/T)*S
    G=N/s.cancel(k/r)
    B=N/s.cancel(k/(r-a))
    E=(46328*h*q/2535-400489*h*p/3510+14837*p**2/2535-2468992*p*q/32955+456000*q**2/28561)/(16*p+13*h)+256*(13*h-9*p)*(72*q-39*p+169*h)/7605
    zero(B.subs(r,a)-E,'printed e2')
    E1 = 7*(13*h*p/27+h*q/2+2*p*p/3+13*p*q/6)/(h+p)-256*h*(9*q+3*p+2*h)/9
    zero(G.subs(r,0)-E1,'printed e1')
    product=(h-3*p)*(18*q-6*p+h)
    E3=(73*h*p/10-18*h*q/5-207*p*p/5+594*p*q/5)/(2*p+h)-512*product/15
    zero(N.subs(r,6)/k.diff(r).subs(r,6)-E3-256*product/15,'printed e3 discrepancy')
    # Table 1 and (3.20). Reduce the two polynomial sums by the cutoff quadratic.
    j,n=s.symbols('j n')
    u=j*(j+3)
    def average(spin,weight):
        mult=(5*(j-1)*(j+4) if spin else (j+1)*(j+2))*(2*j+3)/6
        F=s.summation(s.expand(mult*weight),(j,spin,n))
        avg=s.Poly((F+F.subs(n,n-1))*r*r/768,n,domain='QQ(r)')
        return avg.rem(s.Poly(n*(n+3)-12/r+(-8 if spin else 2),n,domain='QQ(r)')).as_expr()
    zero(average(2,(12-r*(u-10))/8)-t2-5*r*(r+3)*(5*r+12)/4608,'(3.11) discrepancy')
    zero(average(0,(144-144*r+r*r*(u*u-8*u-20))/32)-c4+(31*r*r+102*r-108)/768,'(3.12) discrepancy')
    zero(average(2,(12-r*(u-8))/8)-t2,'tensor reconciliation')
    zero(average(0,(144-144*r-r*r*(u*u-8*u-20))/32)-c4,'scalar reconciliation')
    G0=G.subs(r,0)
    q0=s.cancel(-G0.subs(q,0)/G0.diff(q))
    den=13824*P2*g0*(g0+g1)-63*(3*g0+13*g1)
    printed=7*g1*(13*g0+18*g1)+768*P2*g0*(2*g0**2-5*g0*g1-3*g1**2)
    truth=q0.subs({h:P2*g0,p:P2*g1})/(2*P2)
    zero(printed-den*truth-3072*P2*g0**3,'5.5 sign')
    lam=G0.diff(q)
    p0=3*h*(7-512*h)/(1536*h-91)
    p1=3*h*(5-512*h)/(1536*h-85)
    zero(lam.subs(p,p0),'lambda0=0')
    zero(lam.subs(p,p1)-1,'lambda0=1')
    zero(G0.subs(p,p0)+7*h*(1536*h-161)/(18*(1536*h-91)),'order zero')
    Q=h*(13824*h-835)/(18*(1536*h-85))
    zero(G0.subs({p:p1,q:Q}),'compatible')
    source=(G.diff(r)+p*G.diff(h)+q*G.diff(p)).subs({r:0,p:p1,q:Q})
    F=33397665693696*h**4-6667936727040*h**3+312075878400*h**2+4698240000*h-267696875
    zero(source+h*F/(9720*(1536*h-85)**2),'order one')
    check(all(u>0 for u in s.Poly(F.subs(h,h+s.Rational(1,5)),h).all_coeffs()),'resonance exclusion')
    # No compatible origin resonances for any height at p <= -11/50.
    cutoff=s.Rational(-11,50)
    check(-2*s.Rational(161,1536)>cutoff,'zero resonance slope')
    check(s.count_roots(F,-s.oo,s.oo)==4,'quartic roots')
    for lo,hi in ((-28,-27),(29,30),(94,95),(103,104)):
        a0,a1=s.Rational(lo,1000),s.Rational(hi,1000)
        check(F.subs(h,a0)*F.subs(h,a1)<0,'first resonance bracket')
        check(hi<=30 or 3*a1*(5-512*a1)/(1536*a0-85)>cutoff,'first resonance slope')
    d=9*(r-2)**2/4
    Q=(17*r/6-1)/d
    sub={h:-(6+r)/6,p:1,q:Q}
    zero(T.subs(sub),'T*');zero(S.subs(sub),'S*')
    v=(7+(r+6)*Q)/2
    b=s.factor(d*U.subs(sub)/(k*v))
    gamma=s.factor((s.Rational(1,2)+(6-2*r)*Q-d*(l+m*Q)/k)/v)
    div=r*(6-r)*(13*r-18)*(223*r*r-564*r+684)
    pol=-410*r**7-4660*r**6+29519*r**5+25350*r**4-224640*r**3-133056*r**2+1058832*r-816480
    zero((b-1)*div-pol,'cross polynomial')
    check(s.count_roots(pol,2,6)==2 and s.gcd(pol,pol.diff(r))==1,'Sturm')
    check(s.cancel(b/(r-2)**2).subs(r,2)>0,'double zero')
    for i,x in enumerate(('2.70417331880720891505657737527241501858710028838034378541429892200105',
                         '3.19709907598095398609849143522393702591819235')):
        val=s.Rational(x)
        delta=s.Rational(1,2**205 if i==0 else 10**43)
        check((-1)**i*pol.subs(r,val-delta)<0<(-1)**i*pol.subs(r,val+delta),'bracket')
        num=gamma.as_numer_denom()[0]
        check(s.count_roots(num,val-delta,val+delta)==0 and gamma.subs(r,val)<0,'log term')
    zero((S.diff(r)+p*S.diff(h)+q*S.diff(p)+z*S.diff(q))-(-p/2+(2*r-6)*q+d*z),'S derivative')
    check(not any(k=="flint" or k.startswith("flint.") for k in sys.modules),"unexpected FLINT module")
if __name__=='__main__':
    calculate()
    print('Exact DSZ coefficients, e2, germ sign, origin obstructions and both crossover roots verified')
