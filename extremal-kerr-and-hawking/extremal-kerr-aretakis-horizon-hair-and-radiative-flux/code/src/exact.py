"""Exact coefficient checks. sympy rational functions; all tests stop on failure."""
import sympy as s
import platform
print("trace",s.__version__)
R=s.Rational
def eq(tag,a,b=0):
    r=s.cancel(s.expand(a-b))
    if r != 0: raise ArithmeticError((tag,r))
    print("PASS",tag)
x,u,h,b,z,M,w,m,j,t,D,y=s.symbols('x u h b z M w m j t D y',positive=True)
# Ingoing regularization by a logarithmic derivative, a=M
r=M+x
K=(r**2+M**2)*w-M*m
L=-2*b/x-s.I*K/x**2
la=s.Symbol('Lambda')
eq('ingoing d1',2*x*x*L+2*(b+1)*x,2*(1-b)*x-2*s.I*K)
pot=(K**2-2*s.I*b*x*K)/x**2+4*s.I*b*w*r-la
eq('ingoing d0',x*x*(s.diff(L,x)+L**2)+2*(b+1)*x*L+pot,2*s.I*(2*b-1)*r*w-2*b-la)
def wave(F,n):
    return 2*s.diff(F,x,u)+x*x*s.diff(F,x,2)+2*(1-n)*x*s.diff(F,x)+(n*(n-1)-h*(h-1))*F
def up(F,n):
    return s.diff(F,u)+x*x*s.diff(F,x)/2-n*x*F
F=s.Function('F')(x,u)
eq('intertwine',wave(up(F,b),b+1),up(wave(F,b),b))
eq('inverse raising on shell',2*s.diff(up(F,b),x),wave(F,b)+(h+b)*(h-b-1)*F)
phi=u**(-h-b)*(1+x*u/2)**(b-h)
eq('two weights via log derivative',s.powsimp(wave(phi,b)/phi,force=True))
eq('raise',s.powsimp(up(phi,b)/phi,force=True),-(h+b)*(1+x*u/2)/u)
G=phi.subs({h:3,b:2})
eq('regular spin 2 direct',wave(G,2).subs(h,3))
q=s.diff(G,x,5).subs(x,0)
eq('H5',q,-R(15,4))
eq('H6',s.diff(G,x,6).subs(x,0),45*u/4)
eq('radial divergence',s.diff(x**-3*s.diff(F,x)+x**-4*F,x),x**-5*(x*x*s.diff(F,x,2)-2*x*s.diff(F,x)-4*F))
T=s.Symbol('T',positive=True)
# unit amplitude, extract pi times D in physical time; future integral independently
f=(t/(2*M**2))**-5/(16*M**4)
shear=-s.integrate(f,(t,T,s.oo))
tail=s.integrate(shear**2,(T,u,s.oo))*2*M**2/4
eq('tail incl M',tail/q**2,(2*M**2)**7/(100800*u**7))
eq('factorization',100800,2**6*3**2*5**2*7)
print('pi D / H^2 =',s.factor(tail/q**2))
for k in range(3,7):
    bump=x**k*(1-x)**k
    I=s.integrate(s.expand(bump),(x,0,1))
    J=s.integrate(s.expand(s.diff(bump,x,k)**2),(x,0,1))
    fac=s.factorial
    eq('bump mass '+str(k),I,fac(k)**2/fac(2*k+1))
    eq('test norm '+str(k),J,fac(k)**2/R(2*k+1))
    fk=phi.subs({h:k,b:0})
    P=abs(s.diff(fk,x,k).subs(x,0))
    B=abs(s.diff(fk,x,k+1).subs(x,0))
    H=s.diff(phi.subs({h:k,b:2}),x,k+2).subs(x,0)
    eq('scalar to gravity '+str(k),s.diff(fk,x,k).subs(x,0)*(k-1)*(k-2),4*H)
    c=R(k*(k-1),2)*I**2/J/4/2**(2*k+1)/(64*k**2*(k+1)**2)
    a=s.cancel(B**(2*k+1)/(P**(2*k+3)*64*(k+1)**2*(2*k+1)*u**(2*k+1)))
    print('h, H/A, pi*tail, pi*c, pi*family',k,H,s.factor(1/(H**2*64*(k+1)**2*(2*k+1))),c,a)
    if not a>c>0: raise ArithmeticError(("family",k,a,c))
    if k==3:
        eq('lower',c,R(1,158544691200))
        eq('equality scaling, slack',a,R(243,44800))
        eq('identity from continuity law',
            s.diff((x*x*s.diff(F,x)**2+6*F**2)/2,u)-s.diff(s.diff(F,u)**2+x*x*s.diff(F,x)*s.diff(F,u),x),
            -s.diff(F,u)*wave(F,0).subs(h,3))
# Metric gap to third order with vanishing first-order parameters
a,c,e,l,X,Y,eta=s.symbols('a c e l X Y eta')
mf=M+l*l*a+l**3*c
jf=M*M+l*l*j+l**3*e
eq('Kerr delta through cubic',s.series(mf**2-jf**2/mf**2,l,0,4).removeO(),
   4*M*(l*l*(a-j/(2*M))+l**3*(c-e/(2*M))))
rad=M+l*X; spin=M**2-l*l*eta
norm=rad**2-2*M*rad+spin-2*(rad**2+spin)*l*l*Y+spin*(1-z*z)*l**4*Y**2
eq('sheet speed',s.expand(norm).coeff(l,2),X**2-eta-4*M*M*Y)
area=s.sqrt((r*r+M*M)**2-M*M*x*x*(1-z*z))
eq('area derivative over 2pi',s.integrate(s.diff(area,x).subs(x,0),(z,-1,1)),4*M)
eq('shear Hessian',s.diff((a*l+c*l**2+e*l**3)**2,l,2).subs(l,0),2*a*a)
eq('cubic',s.diff((a*l+c*l**2+e*l**3)**2*(1+l*j),l,3).subs(l,0),6*(2*a*c+j*a*a))
eq('quartic at saturation',s.diff((c*l**2+e*l**3)**2,l,4).subs(l,0),24*c*c)
# m_f=1, J_f=1-2*l^2, D=1. Positive branch 0<l<1.
vexact=2+1/(t*s.sqrt(1-t*t))
eq('finite cutoff first correction',s.limit(vexact-1/t,t,0,dir='+'),2)
# Independently derive compact radial coefficients for the evolution
r=1/y
g=2+4*y
delta=(r-1)**2
dr=lambda u:-y*y*s.diff(u,y)
U,V,W=[s.Function(i)(y) for i in ['U','V','W']]
P=y*U; R1=dr(P)-g*y*V; R2=dr(R1)-g*(dr(y*V)-g*y*W)
pde=s.expand((delta*R2-2*(r-1)*R1+2*(1+r*r)*(dr(y*V)-g*y*W)-6*r*y*V)/y)
eq('compact coefficients',pde,(16*y*y-24*y-16)*W+(2-14*y*y+8*y**3)*s.diff(V,y)+(8-30*y+12*y*y)*V+
  (1-y)**2*y*y*s.diff(U,y,2)+(6*y-10*y*y+4*y**3)*s.diff(U,y)+(4-6*y+2*y*y)*U)
for name,aa,bb,cc,ek,ej in [
    ('B',0,2-14*y*y+8*y**3,8-30*y+12*y*y,2-14*y*y+8*y**3,8-2*y-12*y*y),
    ('C',y*y*(1-y)**2,6*y-10*y*y+4*y**3,4-6*y+2*y*y,2*y+2*y*y-4*y**3,2*y+2*y*y)]:
    eq('tau J '+name,bb-2*s.diff(aa,y),ek)
    eq('tau J2 '+name,cc-s.diff(bb,y)+s.diff(aa,y,2),ej)
r=1+x;g=2+4/r
data=3/r**7-2/r**8
eq('charge by residue',6*s.series(2*(r*r+1)*s.diff(data,x)-6*r*data-g*(x*x*s.diff(data,x)+x*data),x,0,5).removeO().coeff(x,4),24816)
# Independent direct time jets in tau, rationally rescaled angular basis
for n in (2,3,4):
    al=lambda l:R((l+1)**2-4,(2*l+1)*(2*l+3))
    Z=s.zeros(n);S=s.zeros(n);Lam=s.zeros(n)
    for i in range(n):
        ell=i+2;S[i,i]=1-al(ell)-al(ell-1);Lam[i,i]=ell*(ell+1)-2
        if i+1<n: Z[i,i+1]=4*al(ell);Z[i+1,i]=-4
        if i+2<n: S[i,i+2]=al(ell)*al(ell+1);S[i+2,i]=1
    I=s.eye(n)
    def jet(u,k):
        return s.series(u,x,0,k+1).removeO().expand()
    def small(A,k):
        return A.applyfunc(lambda z:jet(z,k))
    G=jet(g,6)
    mat=small(S+I*(x*x*G*G-2*(r*r+1)*G),5)
    inv0=mat.subs(x,0).inv()
    def solve(rhs,k):
        sol=s.zeros(n,1)
        for i in range(k+1):
            sol+=inv0*(rhs-mat*sol).applyfunc(lambda a:a.expand().coeff(x,i))*x**i
        return sol
    jets=[s.Matrix([jet(data,5)]+[0]*(n-1)),s.zeros(n,1)]
    for k in range(2,6):
        f,p=jets[-2:]
        rhs=(2*(r*r+1)-2*x*x*G)*p.diff(x)+(Z+I*(-6*r+2*x*G-x*x*s.diff(G,x)))*p+x*x*f.diff(x,2)-2*x*f.diff(x)-Lam*f
        jets.append(solve(-rhs,5-k))
    delay=jet(-2*x-4*s.log(r),5)
    def at_v(jj):
        return sum((small(jj[k]*delay**k/s.factorial(k),5) for k in range(len(jj))),s.zeros(n,1))
    U=at_v(jets); V=at_v(jets[1:])
    current=2*(r*r+1)*U.diff(x)+(Z-6*r*I)*U+S*V
    eq('fixed v jets n='+str(n),6*current[0].expand().coeff(x,4),24816)
print('ALL EXACT PASS')
