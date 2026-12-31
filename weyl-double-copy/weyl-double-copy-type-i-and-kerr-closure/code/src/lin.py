# Linearised gravity on vacuum type D (Kerr family): fields f=phi1/phi1bg, a=phi0/phi1bg, b=phi2/phi1bg ; Psi0=-(3/2)Psi2 a^2, Psi4=-(3/2)Psi2 b^2
# all first derivatives of a,b algebraic. Schwarzschild: tau=tau'=0, rho,rho' real.
import sympy as sp, sys
kerr=len(sys.argv)>1 and sys.argv[1]=='kerr'
r,rp,X,t,tp,R=sp.symbols('r rp X t tp R')   # rho,rho',Psi2,tau,tau', R=rho/rhobar
a,b,f1,f2,f3,f4=sp.symbols('a b f1 f2 f3 f4')
if not kerr: t=tp=sp.Integer(0); R=sp.Integer(1)
rb,rpb,Xb=r/R,rp/R,X/R**3; tpb,tb=-t/R,-tp/R        # conj: rho/rhobar=rho'/rho'bar=-tau/tau'bar=-tau'/taubar=R
Y=( t*(tp-tb) + 2*r*rp-2*r*rpb+t*tb*(1-R)+X-R*Xb )/2   # eth' tau = eth tau'
op={'p':{},'e':{},'E':{},'P':{}}  # tho, eth, eth', tho'
def bg(o,g,v): 
    if g.is_Symbol: op[o][g]=v
s_=sp.Symbol
bg('p',r,r**2); bg('e',r,(r-rb)*t); bg('E',r,2*r*tp); bg('P',r,r*rpb-t*tb-X+Y)
V2=rp*rb-tp*tpb-X+Y   # tho rho' = rho' rhobar - tau' tau'bar - Psi2 + eth tau'
bg('P',rp,rp**2); bg('E',rp,(rp-rpb)*tp); bg('e',rp,2*rp*t); bg('p',rp,V2)
for o,k in (('p',r),('e',t),('E',tp),('P',rp)): bg(o,X,3*k*X)
if kerr:
    bg('p',t,(t-tpb)*r); bg('e',t,t**2); bg('E',t,Y); bg('P',t,2*rp*t)
    bg('P',tp,(tp-tb)*rp); bg('E',tp,tp**2); bg('e',tp,Y); bg('p',tp,2*r*tp)
    # dln R = conj(zeta)... : tho: rho-rhobar ; eth: tau-tau'bar ; eth': tau'-taubar ; tho': rho'-rho'bar
    bg('p',R,R*(r-rb)); bg('e',R,R*(t-tpb)); bg('E',R,R*(tp-tb)); bg('P',R,R*(rp-rpb))
Dl=f1*f4-f2*f3; S=-sp.Rational(3,2)*X*a**2/Dl; T=-sp.Rational(3,2)*X*b**2/Dl
op['p'].update({a:r*a+S*f3,b:f3-r*b}); op['e'].update({a:t*a+S*f4,b:f4-t*b}); op['E'].update({a:f1-tp*a,b:tp*b+T*f1}); op['P'].update({a:f2-rp*a,b:rp*b+T*f2})
G2={}
for o in 'peEP':
    for g in (f1,f2,f3,f4): G2[o,g]=sp.Symbol(o+str(g)); op[o][g]=G2[o,g]
def D(o,x):
    x=sp.sympify(x); return sum(sp.diff(x,g)*op[o][g] for g in x.free_symbols if g in op[o])
K=r*rp*0
def com(o1,o2,d,x,p,q):   # d: dict of first derivs of x ; returns [o1,o2]x per GHP type D
    if (o1,o2)=='pe'or(o1,o2)==('p','e'): return rb*d['e']-tpb*d['p']-q*(-rb*tpb)*x
    if (o1,o2)==('p','E'): return r*d['E']-tp*d['p']-p*(-r*tp)*x
    if (o1,o2)==('P','E'): return rpb*d['E']-tb*d['P']+q*(-rpb*tb)*x
    if (o1,o2)==('P','e'): return rp*d['e']-t*d['P']+p*(-rp*t)*x
    if (o1,o2)==('p','P'): return (tb-tp)*d['e']+(t-tpb)*d['E']-p*(-t*tp+X)*x-q*(-tb*tpb+Xb)*x
    if (o1,o2)==('e','E'): return (rpb-rp)*d['p']+(r-rb)*d['P']+p*(r*rp+X)*x-q*(rb*rpb+Xb)*x
prs=[('p','e'),('p','E'),('P','E'),('P','e'),('p','P'),('e','E')]
def comm(g,p,q): 
    d={o:op[o][g] for o in 'peEP'}; return [D(o1,d[o2])-D(o2,d[o1])-com(o1,o2,d,g,p,q) for o1,o2 in prs]
if __name__=='__main__':
    # background consistency
    for g,p,q in ((r,1,1),(rp,-1,-1),(X,0,0))+(((t,1,-1),(tp,-1,1),(R,0,0)) if kerr else ()):
        print('bg',g,[sp.simplify(e) for e in comm(g,p,q)],flush=True)
