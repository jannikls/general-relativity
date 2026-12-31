# exact identities behind the axis theorem (sympy) + independent numerical test of the finite-kappa contour potential
import sympy as sp, mpmath as mp, random
x,c,m,s,eps,t,p,b,z,g,w=sp.symbols('x c m s epsilon t p beta z g w');I=sp.I
# angular: Q = -d(1-x^2)d + (m+s x)^2/(1-x^2) - s^2 + ... with L eigenvalue l(l+1): L=-d(1-x^2)d+(m+s x)^2/(1-x^2)+s^2-... 
def Lop(f,mm,ss): return -sp.diff((1-x**2)*sp.diff(f,x),x)+(mm**2+ss**2+2*mm*ss*x)/(1-x**2)*f
def Qop(f,mm,ss): return Lop(f,mm,ss)+(c**2-2*c*mm+2*ss*c*x-c**2*x**2)*f
psi=(1+x)**((m+2)/2)*(1-x)**((m-2)/2)*sp.exp(c*x)
print('L normalisation (l=2,m=2,s=-2):',sp.simplify(Lop((1+x)**2,2,-2)/(1+x)**2))
print('sectoral identity:',sp.simplify(sp.simplify(Qop(psi,m,-2)/psi)-(m*(m+1)-2*c*(m+2)+2*c*(m-1)*x)))
# radial Riccati in v=theta S/S and Y form
S=sp.Function('S');q=z*(1-eps*z/2);P=t+p*z+z**2;B=-(1-eps*z)+I*P;C=b-3*I*(z+p/2)
Yf=sp.Function('Y')
# y=g*Y(g), g=1/z, w=g-eps/2 ; residual of q(y'+y^2)+B y + C times g
yy=g*Yf(g);dy=-g**2*sp.diff(yy,g);sub={z:1/g}
res=sp.expand(sp.simplify(g*((q.subs(sub))*(dy+yy**2)+B.subs(sub)*yy+C.subs(sub))))
W=g-eps/2;cb=I*(1+p*g+t*g**2)-g**2+eps*g
tgt=cb*Yf(g)+W*g*(Yf(g)**2-Yf(g))-W*g**2*sp.diff(Yf(g),g)+b*g-3*I*(1+p*g/2)
print('Y-form residual:',sp.simplify(res-tgt))
# contour: z=sqrtM sin^2(k u)/(2k^2), chi''+M^2 PP chi=0, PP=1+f^2+g0+g1
mp.mp.prec=int(__import__("os").environ["BITS"]);random.seed(1);worst=0
for _ in range(6):
    M=mp.mpf(random.uniform(3,30));k=mp.mpf(random.uniform(.05,.9));p_=mp.mpf(random.uniform(0,1));t_=mp.mpf(random.uniform(-1,2));e_=4*k*k/mp.sqrt(M);be=M**1.5/2
    u0=mp.mpc(random.uniform(.2,1.2),.8)
    zz=lambda u:mp.sqrt(M)*mp.sin(k*u)**2/(2*k*k)
    pp=lambda z:(-(1-e_*z)+1j*(t_+p_*z+z*z))/(z*(1-e_*z/2)); qq=lambda z:(be-3j*(z+p_/2))/(z*(1-e_*z/2))
    Z=zz(u0);In=qq(Z)-mp.diff(pp,Z)/2-pp(Z)**2/4
    d1=mp.diff(zz,u0);d2=mp.diff(zz,u0,2);d3=mp.diff(zz,u0,3);sch=d3/d1-mp.mpf(3)/2*(d2/d1)**2
    tot=d1**2*In+sch/2
    us=mp.sin(2*k*u0)/(2*k);ZZ=mp.sin(k*u0)**2/(2*k*k);rho=p_/mp.sqrt(M);tau=t_/M;f=(tau+rho*ZZ+ZZ**2)/us;fp=rho+2*ZZ-mp.cos(2*k*u0)/us*f
    g0=(9*k*k-15/(4*us*us))/M**2;r=[abs(tot/M**2-(1+f*f+g0+sg*4j*fp/M)) for sg in (1,-1)];worst=max(worst,r[1]);print(mp.nstr(r[0],3),mp.nstr(r[1],3))
if not worst < mp.mpf(2)**(32-mp.mp.prec):
    raise ArithmeticError("wrong contour sign or excessive normal-form error")
print('contour potential worst',mp.nstr(worst,3))
