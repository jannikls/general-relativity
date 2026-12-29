"""Independent identities for the angular estimate and the two real radial pairings."""
import sympy as sp
from sympy import symbols, I, Rational as R, diff

def chk(name, expr):
    z = sp.cancel(sp.together(expr))
    if z != 0:
        raise ArithmeticError((name,sp.factor(z)))
    print("ok",name, flush=True)

print("SymPy",sp.__version__)
u,m,al,h,tau,w = symbols("u m al h tau w", real=True)
Y=1-u**2
G=1+al*u**2
X=1+al
P=Y*G
U=w*Y-X*m
L=(U-diff(P,u))**2/P+4*diff(U,u)-R(3,2)*diff(P,u,2)
L0=G*(m-2*u)**2/Y+al*(2*m**2+10*u**2)+al**2*Y*(m+2*u)**2/G+3*(1-al)
K1=-2*X*(m+2*u)/G
K2=Y/G
chk("physical L, spin -2",L-L0-K1*w-K2*w*w)
perturbed=L0+X/G*((-4*u+2*al*m*u**2)*tau*w-u**2*w**2)-2*X*m*tau*w+w**2
chk("joint interpolation",perturbed.subs(w,tau*w)-(1-tau**2)*L0-tau**2*L)
chk("frequency difference from spherical", (K1+2*(m+2*u))*w+(K2-Y)*w*w+al*Y/G*(2*(m+2*u)*w+u*u*w*w))
for low,ell in ((1,2),(2,m)):
    A=ell-low
    B=ell+low
    az=low if low==1 else m
    r=-A/(2*(1-u))+B/(2*(1+u))
    J=(az-2*u)**2/Y+3-2*(az+2*u)*w+Y*w**2
    def ground(r):
        return J-Y*(diff(r,u)+r*r)-diff(Y,u)*r
    lam=2*w/(ell+1)
    g=ground(r+lam)
    base=ell*(ell+1)-1-2*az*w-4*low*w/(ell+1)+Y*w*w*(1-R(4)/(ell+1)**2)
    chk("Jacobi test m="+str(az),g-base)
    if low==2:
        b=w**2/(3*(2*m+3))
        a=2*(w+b)/(m+1)
        imp=(2*(m+1)-8/(m+1))*b + Y*(w**2-(2*m+3)*b-(a+b*u)**2)
        chk("quadratic Jacobi improvement",ground(r+a+b*u)-base+Y*w*w*(1-4/(ell+1)**2)-imp)

p,p1,q,q1,q2,q3,V,V1,G,G1,G2,F,F1,F2,A,B,D,E,H,J=symbols(
    "p p1 q q1 q2 q3 V V1 G G1 G2 F F1 F2 A B D E H J",real=True)
jets={p:p1,q:q1,q1:q2,q2:q3,V:V1,G:G1,G1:G2,F:F1,F1:F2,A:D,B:E,D:H,E:J}
def der(v):
    return sum(diff(v,k)*j for k,j in jets.items())
w=A+I*B
dw=der(w)
op=-der(p*dw)-2*I*q*dw+(V-I*q1)*w
amp=A*A+B*B
kin=D*D+E*E
dot=A*D+B*E
rot=A*E-B*D
cur=-p*F*q*kin-p*F*q1*dot+(V*F*q+p*der(F*q1)/2)*amp
rhs=(p1*F*q-p*F1*q-2*p*F*q1)*kin+(q*der(F*V)+der(p*der(F*q1))/2)*amp
for phase in (1,-1):
    h=(V*A+phase*(2*q*E+q1*B)-p1*D)/p
    j=(V*B-phase*(2*q*D+q1*A)-p1*E)/p
    chk("current derivative phase "+str(phase),(der(cur)-rhs).subs({H:h,J:j}))
flux=F*V*amp-p*F*kin-2*p*G*dot+p*G1*amp
bulk=(p*(2*G+F1)-p1*F)*kin+2*(2*G*q-F*q1)*rot+((2*G-F1)*V-F*V1-der(p*G1))*amp
chk("strip integration, all boundary terms",2*sp.re(op*sp.conjugate(G*w+F*dw))-der(flux)-bulk)
print("PASS independent angular and radial forms")
