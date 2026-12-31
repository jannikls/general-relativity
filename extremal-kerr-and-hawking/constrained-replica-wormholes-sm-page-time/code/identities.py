"""Independent exact checks of local geometric and variational identities."""
import sympy as s
def zero(e):
    v=s.factor(s.trigsimp(e))
    if v!=0: raise ValueError(v)
def run():
    x,b,q,m,r,d,G,beta=s.symbols('x b q m r d G beta', positive=True)
    pi=s.pi
    # ds^2 = dx^2 + A^2 dt^2 + R^2 dOmega_2^2
    # sectional curvatures in (x,t), (x,theta), (t,theta), (theta,phi)
    def invariants(a,h,k,l):
        ric=[a+2*h,a+2*k,h+k+l,h+k+l]
        scalar=sum(ric)
        ric2=sum(z*z for z in ric)
        riem2=4*(a*a+2*h*h+2*k*k+l*l)
        return ric,scalar,riem2-2*ric2+scalar**2/3,riem2-4*ric2+scalar**2
    R=s.sqrt(x*x+b*b)
    z=b*b/R**4
    Ric,S,C,E=invariants(0,-s.diff(R,x,2)/R,0,(1-s.diff(R,x)**2)/R**2)
    for i,v in enumerate(Ric): zero(v+(2*z if i==0 else 0))
    zero(S+2*z)
    zero(C-16*z*z/3)
    zero(E)
    zero(s.integrate(4*pi*beta*R**2*s.factor(C),(x,-s.oo,s.oo))-8*pi**2*beta/b)
    zero(s.integrate(beta*R**2*(-s.factor(S)+2*z)/(4*G),(x,-s.oo,s.oo))-pi*beta*b/G)
    # O(4) in proper gauge, then in conformal gauge
    t=b**4/r**6
    Ric,S,C,E=invariants(-2*t,-2*t,t,t)
    zero(S+6*t)
    zero(C)
    zero(E+48*t*t)
    eta=s.symbols('eta',real=True)
    a=b*s.sqrt(s.cosh(2*eta))
    zero((s.diff(a,eta)/a)**2-1+b**4/a**4)
    zero(s.diff(s.diff(a,eta)/a,eta)/a-2*b**4/a**5)
    zero(s.integrate(1/a**2,(eta,-s.oo,s.oo))-pi/(2*b**2))
    # magnetic RN exterior, trace and Weyl contraction
    f=1-2*m/r+q**2/r**2
    fp=s.diff(f,r)
    Ric,S,C,E=invariants(-s.diff(fp,r)/2,-fp/(2*r),-fp/(2*r),(1-f)/r**2)
    for sign,v in zip([-1,-1,1,1],Ric):zero(v-sign*q**2/r**4)
    zero(S)
    zero(C-48*(m/r**3-q**2/r**4)**2)
    zero(s.integrate(8*pi*beta*r*r*s.factor(C),(r,b,s.oo))-
         128*pi*beta/b*((m/b)**2-s.Rational(3,2)*m*q**2/b**3+s.Rational(3,5)*q**4/b**4))
    # exterior subtractions in units beta/G
    zero(s.limit(-(r**2*fp/2+2*r*f-2*r*s.sqrt(f))/2,r,s.oo)-m/2)
    ext=m/2+(r**2*fp/2+2*r*f)/2+q**2/(2*r)
    zero(ext-m-r*f)
    sol=(b+2*q*q/b)/3
    zero((r*fp-2*f).subs({m:sol,r:b}))
    zero(2*ext.subs({r:b,m:sol})-(4*b+2*q*q/b)/3)
    A=b+q*q/b+d*d/b**3
    dz=b**2*(b*b-q*q)/3
    zero(s.diff(A,b).subs(d**2,dz))
    zero(s.diff(A,b,2).subs(d**2,dz)-(4-2*q*q/b**2)/b)
    # two independent principal curvatures on a pure-tension shell
    k,j1,j2,j3=s.symbols('k j1 j2 j3')
    H=j1+j2+j3
    J=H**2-j1**2-j2**2-j3**2-2*k*H
    at={j1:k,j2:k,j3:k}
    zero(J.subs(at))
    for j in at:zero(s.diff(J,j).subs(at)-2*k)
    # compact hyperbolic core in units beta/G per exterior
    zero(ext.subs({r:b,q:b})-(b+b*f.subs({r:b,q:b})/2))
    # radial master operator and a zero-energy solution
    y=(3-2*r)/(4*r-3)
    zero(s.diff(r*(r-1)*s.diff(y,r),r)+6*y/(4*r-3)**2)
    # independent finite-state counterexample with equal entropy
    p=[s.Rational(1,2),s.Rational(1,8),s.Rational(1,8),s.Rational(1,8),s.Rational(1,8)]
    zero(sum(p)-1)
    zero(s.expand_log(sum(v*s.log(v) for v in p)+s.log(4),force=True))
    zero(sum(v*v for v in p)-s.Rational(5,16))
if __name__=='__main__':
    run()
    print('Exact identities passed')
