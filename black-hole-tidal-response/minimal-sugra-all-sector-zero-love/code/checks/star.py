if not __debug__:
    raise SystemExit("Disable Python optimization for these checks.")
"""KK curvature flux + sigma-model equations. No target code or data loaded."""
import sympy as S
r,b,s,L,n,p,H,P,g=S.symbols('r b s L n p H P g')
u,j=r-s,r-b
h=b-s
F,G=u/r,j/r
D=u*j
def check(e):
    num=S.together(e).as_numer_denom()[0]
    if S.expand(num)!=0 and S.rem(num,4*p*p-3*b*s,p)!=0:raise ValueError(S.factor(e))
# Background lapse Ricci via div(D d log lapse) and sphere curvature.
for X in [F,G]:
    check(-S.diff(D*X.diff(r)/X,r)/(2*r*r)+2*p**2/(3*r**4))
check(1-(r*F*G).diff(r)-4*p**2/(3*r**2))
A,B=[X.diff(r)/(2*X) for X in (F,G)]
check(-(A+B).diff(r)-A*A-B*B-(A+B)*(A+B+2/r)+2*p*p/(3*r**2*D))
print('background Ricci t,y,sphere,r PASS')
# Treat H as the canonical scalar flux / L. H'=P.
def dr(e):
    return S.cancel(S.diff(e,r)+P*S.diff(e,H)+L*H/D*S.diff(e,P))
def system(a,degree,c):
    w,v,z,q=a
    def twist(X,f,source):
        return S.cancel(-r*dr(D/r**2*X*dr(f/X))+degree*f/r+source/r)
    return [twist(F,w,4*v),-u/r*dr(r*j*dr(v))+degree*(v+3*b*s*w/(4*r*r))+3*b*s*c*F*dr(q),
            twist(G,z,3*b*s*q),-j/r*dr(r*u*dr(q))+degree*(q+z/r**2)+4*c*G*dr(v)/3]
# Normalised rational maps transcribed from the mathematical statement.
maps=[
 (6*(u*(b*s-h*r)*P+(L*r*s+h*u)*H)/(L*b*s*r**2),
  3*(u*P-3*h*H/b)/(2*r),
  3*(j*(2*h*r-b*s)*P-(L*b*r+2*j*h)*H)/(L*b*r**2),-G*P/b),
 (2*F*H/(b*s*r),F*((b+2*s)-3*b*s/r)*P/(2*b*s),
  G*H/(b*r),G*((2*b+s)-3*b*s/r)*P/(3*b**2*s)),
 (-6*F*(P-H/r)/(b*s),-3*L*H/(2*b*r),3*G*(P-H/r)/b,L*H/(b*s*r)),
 (-2*F*((b+s-b*s/r)*P-(b+s)*H/r)/(b**2*s**2),
  -L*H*(3*b*F+s)/(2*b**2*s*r),G*P/(b*r),L*H*(3*b/r-2)/(3*b**2*s*r))]
def physical(a):return [a[0]*r,a[1],a[2]*r,a[3]]
lead=[]
for i,row in enumerate(maps):
    for e in system(physical(row),L,1):check(e)
    for f in row[2:]:check(f.subs({r:b,H:0}))
    out=[]
    for f in row:
        # Laurent valuation on analytic polynomial seeds after H=D*P'/L.
        S.Poly(S.cancel(f.subs(H,D*H/L)*r**2),r)
        z=S.cancel(f.subs({P:1,H:r/(n+1),L:n*(n+1)}))
        num,den=z.as_numer_denom()
        out.append(S.cancel(S.Poly(num,r).nth(S.degree(den,r))/S.LC(den,r)))
        if S.degree(num,r)>S.degree(den,r):raise ValueError(z)
    print('map',i+1,'four flux residuals, cap, Laurent floor PASS',out)
    lead.append(out)
d=S.factor(S.Matrix(lead).det(method='berkowitz'))
check(d-3*n**2*(n-1)*h**4/(b**6*s**4*(n+1)**3))
print('source',d,'tail',S.factor(d.subs(n,-n-1)))
# Direct r-series, successively remove all powers through the resonance.
for ell in (2,3):
    l=ell*(ell+1)
    for idx in range(4):
        a=[r**ell*int(i==idx) for i in range(4)]
        for power in range(ell-1,-ell-2,-1):
            raw=system(physical(a),l,g)
            residual=[S.expand(S.cancel(v)).coeff(r,power) for v in raw]
            if power==-ell-1:break
            a=[v-r**power*f/(l-power*(power+1)) for v,f in zip(a,residual)]
        beta=[S.factor(-z/(2*ell+1)) for z in residual]
        for z in beta:
            for lam in (1,-1):check(z.subs(g,lam))
        if idx==0 and ell==2:
            check(beta[0]+3*b**3*s**2*(1-g**2)/20)
            print('unit w',a,'beta',beta)
            print('controls',[(q,beta[0].subs({b:2,s:1,g:q})) for q in (0,S.Rational(1,2),1,-1)])
    print('ell',ell,'all 16 resonances zero at both signs')
# Electric checks in sigma model coordinates, with variations of base Ricci tensor.
a=h/2
C=(b+s-2*b*s/r)/h
dsig=(A+B)
ddel=A-B
dchi=p/r**2
check(dr(D*dsig)-4*r**2*dchi**2/3)
check(dr(D*ddel));check(dr(r*r*dchi))
check((D.diff(r)**2-4*D)/(2*D**2)-ddel**2/2-3*dsig**2/2+2*r*r*dchi**2/D)
J=L*H/D
T=dr(J)*D
def lapf(f):return dr(D*dr(f))-L*f
for i,(dlt,sg,chi,k) in enumerate([
    (-3*P,-C*P,-p*D*P/(a*r*r),0),
    (0,3*b*s*L*H/(2*a*r),3*p*C*L*H/(2*r),0),
    (T,-C*T,-p*D*T/(a*r*r),2*a*J)]):
    # sigma, delta, chi equations
    check(lapf(dlt)+2*D*dr(k)*ddel)
    check(lapf(sg)+2*D*dr(k)*dsig-8*r*r*dchi*(dr(chi)-sg*dchi)/3)
    check(dr(r*r*(dr(chi)+2*(k-sg)*dchi))-r*r*L*chi/D)
    check(-dr(k)-ddel*dlt/2-3*dsig*sg/2+2*r*r*dchi*chi/D)
    check(L*k-dr(dr(D*k)))
    check(-2*dr(D*dr(k))/D-ddel*dr(dlt)-3*dsig*dr(sg)+4*r*r*dchi*(dr(chi)-sg*dchi)/D)
    for f in [dlt,sg,chi,k,(r*r*dr(chi)+2*p*(k-sg))/L]:
        if S.cancel(S.sympify(f).subs(H,D*H/L)).as_numer_denom()[1].subs(r,b)==0:raise ValueError(f)
    check(S.cancel((3*sg-dlt).subs(H,D*H/L)).subs({r:b,H:L*P/h}))
    print('electric',i+1,'scalar, three Ricci equations, cap and reconstruction PASS')
phi=u*J
check(dr(j*j*dr(phi))-L*j*phi/u)
check(C**2-4*p*p*D/(3*a*a*r*r)-1)
print('mixed Killing and boost identity PASS')
