if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
# m=0 angular identity: |(A-dl/2)U|^2 - (C+dl/2)^2|U|^2 = density + d/dtheta(B), exact, U=(alpha,beta)=(s^{3/2}p, s^{5/2}r)
import sympy as sp
th,z,h,dl,C,be,b=sp.symbols("theta z h dl C be b"); s,c=sp.sin(th),sp.cos(th)
p,r=sp.Function("p")(th),sp.Function("r")(th); T=sp.Rational(3,2)*c/s
al=s**sp.Rational(3,2)*p; bt=s**sp.Rational(5,2)*r
u1=(-C-dl/2-z*b*c)*al-(sp.diff(bt,th)+T*bt)+z*(1+be)*s*bt
u2=(sp.diff(al,th)-T*al)+z*(1+be)*s*al+(C-dl/2+z*b*c)*bt
P1=s**sp.Rational(3,2)*sp.diff(p,th); Rprime=s**sp.Rational(5,2)*sp.diff(r,th)
e1=2-be+dl*b; e2=4+be-dl*b; Y=P1-dl*bt
dens=Y**2-z/2*e1*s*Y*al+z**2*(b**2+s**2)*al**2+Rprime**2-z/3*e2*s*Rprime*bt+z**2*(b**2+s**2)*bt**2
diff=u1**2+u2**2-(C+dl/2)**2*(al**2+bt**2)-dens
k=sp.symbols("k0:8")
B=k[0]*z*s**4*p**2+k[1]*z*s**6*r**2+k[2]*s**4*p*r+k[3]*s**4*c*p*r*z+k[4]*s**4*c*r**2+k[5]*s**3*c*p**2+k[6]*s**4*c*p*r+k[7]*z*s**5*p*r
E=sp.expand((diff-sp.diff(B,th)))
S,Cc,pp,rr,p1,rprime=sp.symbols("S Cc pp rr p1 rprime")
E=E.subs({sp.diff(p,th):p1,sp.diff(r,th):rprime}).subs({p:pp,r:rr}); E=sp.expand(sp.powsimp(E.subs({s:S,c:Cc})))
E=sp.expand(sp.simplify(E)); 
# rational parametrisation: Q=3t/(2(1-t^2)), dl=2t, C=(1-t^2)/t
t_=sp.symbols("t",positive=True); Qr=3*t_/(2*(1-t_**2)); D=1-Qr**2
rel={C:(1-t_**2)/t_,be:2*Qr**2/D,b:2*Qr/D,dl:2*t_}
E=sp.expand(sp.expand(E.subs(rel))*S**2)
E=sp.rem(sp.Poly(E,Cc),sp.Poly(Cc**2+S**2-1,Cc)).as_expr()
eqs=[sp.together(e) for e in sp.Poly(sp.expand(E),pp,rr,p1,rprime,S,Cc,z).coeffs()]
sol=sp.solve([sp.numer(e) for e in eqs],k,dict=True); print("boundary coefficients:",{str(a):sp.factor(b_) for a,b_ in sol[0].items()} if sol else sol)
val={t_:sp.Rational(3,10)}; print("exact residuals at t=3/10:",[sp.nsimplify(e.subs(sol[0]).subs(val)) for e in eqs]); print("residuals all zero:",bool(sol) and all(sp.cancel(sp.together(e.subs(sol[0])))==0 for e in eqs), "equations",len(eqs))
h=e1.subs(rel)-2; print("e1-2 =",sp.factor(sp.simplify(h))," e2-4+h:",sp.simplify(e2.subs(rel)-4+h))
