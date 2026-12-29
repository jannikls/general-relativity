"""Verify the full scalar pullbacks independently."""
import sympy as sp
from sympy import symbols, diff, cancel, Rational as R
if not __debug__:
    raise RuntimeError("Run without -O")

def ck(label, expr):
    z = cancel(sp.together(expr))
    if z != 0:
        raise ArithmeticError((label, sp.factor(z)))
    print("ok", label, flush=True)

print("SymPy", sp.__version__)
x,c,W,nL = symbols("x c W nL")
d=1+x+c
N=(c+d)*(1-x)
delta=(x+d)*(c-1)/N
T=(1+delta)/delta
H=(c-x)/(c-1)
y=symbols("y")
r=(H-x*y)/(H-y)
rp=diff(r,y)
D=(r-x)*(r-1)*(c-r)*(r+d)/W
P=y*(1-y)*(T-y)
ck("coordinate/Jacobian", D/rp**2 - N*delta*P/W)
ck("old infinity connection", diff(rp,y)/rp-2/(H-y))
ck("radial prefactor log derivative", -rp/(r-x)+1/(H-y))

# Abstract cross-ratio variables. E,Y,J,F are residues of i*q/D at x,1,c,-d.
H,T,Y,J,E,z,j = symbols("H T Y J E z j")
F=-Y-J-E
delta=1/(T-1)
Z=1+delta
P=y*(1-y)*(T-y)
rho=1/(H-y)
# iq/D dr has no residue at old infinity and no holomorphic remainder on the sphere.
I=Y/y+J/(y-1)+F/(y-T)
L_D=diff(P,y)/P+4*rho
A,B,C=-Y-E,J+E,F+E
accessory=T*(4*Y-1)*(A-F/Z)+(T+1)*(Y+1)-nL/delta
for s in (-2,2):
    i0,j0,k0,l0=-Y-R(s,2),J+R(s,2),F+R(s,2),E+R(s,2)
    a,b=1+i0+j0+k0+l0,1+i0+j0+k0-l0
    S=-rho+i0/y+j0/(y-1)+k0/(y-T)
    # D=(delta/n)*P*r'^2, iq=(delta/n)*P*r'*I
    slope=diff(P,y)+2*rho*P
    term=P*(diff(S,y)+S*S)+slope*S-P*(I+s*L_D/2)**2-nL/delta
    term+=2*s*(diff(P*I,y)+2*rho*P*I)+R(3,2)*(diff(P*L_D,y)+2*rho*P*L_D)
    g,h,k=1+2*i0,1+2*j0,1+2*k0
    ck(f"{s} physical derivative",slope+2*P*S-P*(g/y+h/(y-1)+k/(y-T)))
    ck(f"{s} physical potential incl accessory",term-accessory-a*b*y)
    # compare all rows symbolically, including cases with a zero entry
    def rows(g,h,k,a,b):
        return (j*T*(j-1+g),accessory-(j-1)*((j-2+g)*(T+1)+T*h+k),(j-1+a)*(j-1+b))
    U,M,Lnext=rows(g,h,k,a,b)
    U1,M1,Lnext1=rows(1+2*A,1+2*B,1+2*C,a,g)
    ck(f"{s} diagonal",M-M1)
    ck(f"{s} adjacent product",U*Lnext-U1*Lnext1)
    ck(f"{s} terminal adjustment", U1*(j-1+g)-U*(j-1+b))

# Evaluate switched Heun operator on h(y(z))=sqrt(z)*y^(-A)*(1-y)^(-B)*(T-y)^(-C)*v(z).
Z=symbols("Z")
T=Z/(Z-1)
delta=Z-1
accessory=T*(4*Y-1)*(A-F/Z)+(T+1)*(Y+1)-nL/delta
y=T*(z-1)/z
yp=diff(y,z)
P=y*(1-y)*(T-y)
H1=(1+2*A)/y+(1+2*B)/(y-1)+(1+2*C)/(y-T)
b=H1*yp-diff(yp,z)/yp
S=1/(2*z)-yp*(A/y+B/(y-1)+C/(y-T))
Pz=(z-1)*(Z-z)
a0=accessory+((1-2*Y)**2-4)*y
ck("switched derivative",Pz*(b+2*S)-diff(Pz,z))
target=-delta*A**2/(z-1)-delta*B**2/(Z-z)-R(1,4)+C**2-(nL-5*(2*Z-1)/4)/z-15*Z*(z-1)/(4*z**2)
ck("switched potential",Pz*(diff(S,z)+S*S+b*S+a0*yp**2/P)-target)

# Check the escape floor using only sum of residues, and the large-frequency convexity identity.
a1,ax,ac=symbols("a1 ax ac")
ad=-a1-ax-ac
ck("escape difference", 4*(a1+ax)*(-ac-ax)-4*ax*ad+4*a1*ac)
t,A,B,R0,F,L2=symbols('t A B R0 F L2')
z=1+(Z-1)*t
P=t*(1-t)
J=z*(A*A/t+B*B/(1-t)-F-R0/z-L2*(z-1)/z**2)
ck("strict trapping curvature", diff(J,t,2)-2*A*A/t**3-2*Z*B*B/(1-t)**3-2*L2*(Z-1)**2/z**3)
ck("log-concavity",P*diff(P*diff(P/z,t)/(P/z),t)+P*(1+Z/z**2))
# Off-spectrum counterexample to any horizon-by-horizon dimension claim.
# x=0, c=2, s=+2, m=omega=0, L=1. The first event coefficient a0 and a2 are free.
T0=R(8,3)
v=T0+1-R(7,5)/R(3,5)
ck("resonant event compatibility at L=1", (v-2*(T0+1))*v/T0+3)
ck("original row two is exceptional", rows(-1,3,3,3,1)[0].subs(j,2))
ck("switched row two is regular", rows(1,1,1,3,-1)[0].subs(j,2)-4*T)
print("PASS direct physical-to-switched analytic bridge")
