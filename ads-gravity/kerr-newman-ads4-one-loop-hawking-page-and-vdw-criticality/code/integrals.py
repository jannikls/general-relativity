"""Angular and radial primitives and version-specific comparisons."""
import sympy as S
from common import finish,check
r,a,z,m,U,N,D,c,b,e,w=S.symbols('r a z m q2 qm2 L2 c b1 b2 atan')
A=a*a
H=r*r+A
X=1-A/D
B=A+D+6*r*r
d=D*H/B
den=r*r+z*z
def even(n):
    return sum((-1)**(j//2)*S.binomial(n,j)*r**(n-j)*z**j for j in range(0,n+1,2))
# Hermite reduction in the angular coordinate z, checked by differentiation
def angle(num,power):
    P=S.Poly(num,z)
    last=0
    rat=0
    for i in range(power-1):
        last=S.cancel((P.nth(2*i)-(2*i-1-2*(power-1))*last)/((2*i+1)*r*r))
        rat+=last*z**(2*i+1)
    rat=rat/den**(power-1)
    check('angular derivative',rat.diff(z)-num/den**power)
    return S.factor((rat.subs(z,a)-rat.subs(z,-a))/a)
ang=angle(48*(m*m*even(6)-2*m*U*even(5)+U**2*even(4))-8*U**2*den**2,5)
em=angle(-2*(U-2*N)*even(4),3)
W=16*(U-2*m*r)*(U*r-m*r*r+m*A)/H**3
F=-4*(U-2*N)*r/H
for out,an in [(W,ang),(F,em)]:
    check('radial derivative',out.diff(r)+an)
    assert S.degree(out.as_numer_denom()[0],r)<S.degree(out.as_numer_denom()[1],r)
j=z/(4*r*r*den**2)+3*z/(8*r**4*den)+3*S.atan(z/r)/(8*r**5)
check('K primitive',j.diff(z)-1/den**3)
J=2*j.subs(z,a).subs(S.atan(a/r),w)/a
K=(3*r**4+2*A*r*r+3*A*A)/(16*A*A*r**3*H)-3*(r**4-A*A)*w/(16*a**5*r**4)
check('radial K',K.diff(r)-a*K.diff(w)/H+J)
check('RN K',S.limit(K.subs(w,S.atan(a/r)),a,0)-S.Rational(2,5)/r**5)
check('K infinity',S.limit(K.subs(w,S.atan(a/r)),r,S.oo))
M=(H*(1+r*r/D)+U)/(2*r)
V=m*D-r*H
T=(3*r**4+(D+A)*r*r-D*(A+U))/(4*r*H*D) # pi*T
check('Euler 64pi^2',((W+16*V/D**2).subs(m,M))-32*X*T)
check('super Euler',(W+16*V/D**2).subs(m,M).subs({U:0,D:A}))
# Extremal expansion at fixed q,a. d is the AdS2 radius squared.
Y=A*(r*r-D)+r*r*(D+3*r*r)
ex={U:Y/D,m:r*(1+(A+2*r*r)/D)}
check('mass stationarity',M.diff(r).subs(ex))
check('temperature slope',2*d*T.diff(r).subs(ex)-1)
r2=-24*d*(3*r*r+A)/(X*D**2)
rf=3*d*em/(X*D)
weyl=4-r2/6-2*d*U**2*J/X
check('ext Euler',(-d/(4*X)*(ang+16*(3*r*r+A)/D**2)).subs(ex)-4)
target=(c*weyl+b*r2+e*rf).subs(ex) # common -4a_E suppressed
# 2112.09444v2 (3.47), as printed, including magnetic charge squared N.
num=(-3*a**7*r*(16*b*r**4+c*(D-r*r)**2)
    +a**5*r**3*(c*D**2+2*(11*c-12*e)*D*r*r-3*(13*c-8*e+80*b)*r**4)
    +a**3*r**5*(15*c*D**2+2*(25*c+24*e)*D*r*r-(49*c+336*b-48*e)*r**4-48*e*D*N)
    +3*a*r**7*(c*D**2+2*(3*c-4*e)*D*r*r-(7*c+48*b+24*e)*r**4+16*e*D*N))
div=2*a*r**5*(D-A)*H*B
old=(num-3*c*H*Y**2*w)/div
new=(num-3*c*H**2*Y**2*w)/div
check('3.47 corrected',new-target)
# 2403.11823v2 (4.45), pure electric case, with powers expanded
stu=(3*a**7*r**5*(c+16*b-2*c*D/r**2+c*D**2/r**4)
     +a**5*r**7*(39*c+240*b-24*e-(22*c-24*e)*D/r**2-c*D**2/r**4)
     +a**3*r**9*(49*c+336*b-48*e-(50*c+48*e)*D/r**2-15*c*D**2/r**4)
     +3*a*r**11*(7*c+48*b+24*e-(6*c-8*e)*D/r**2-c*D**2/r**4)
     +3*c*r**12*(1+A/r**2)**2*(3+(D+A)/r**2-A*D/r**4)**2*w)
check('4.45',-d*stu/(2*a*X*D**2*r**5*H**2)-target.subs(N,0))
def kerr(expr):
    return S.factor(S.together(expr.subs({N:0,D:r*r*(A+3*r*r)/(A-r*r)})))
br=1-(A+3*r*r)/D
stu46=4*c-2*(c-6*b)*d*br/(D-A)
fix46=stu46+2*(c-6*b)*d*A/(r*r*(D-A))
check('4.46 corrected',kerr(fix46-target))
s=H/(D-A)
check('ext entropy variable',kerr(target-4*c-4*(c-6*b)*s**2*(2+3*s)/(1+6*s+6*s*s)))
# 2210.16230v2 Appendix B and §4
B16=12*H*(A+3*r*r-D)/((A-D)*B)
B17=2*(r*r+D)*(A*A*(D-3*r*r)+4*A*r*r*(r*r+D)-r**4*D+3*r**6)/(r*r*D*H*B)
kp=2*(c*A**2*D**2+3*(c-6*b)*r**8+((4*c-42*b)*A+(2*c+6*b)*D)*r**6+
    ((8*c+12*b)*A*D-(3*c+30*b)*A*A-c*D**2)*r**4+
    (4*c*A*D**2+(6*b-2*c)*A**2*D-6*b*A**3)*r**2)/(r*r*(D-A)*H*B)
check('B16 repaired',kerr(B16-12*d*A/(r*r*(D-A))-r2))
check('B17 missing Xi inverse',kerr(B17/X-weyl.subs(ex)))
check('4.22 Weyl intact',kerr(kp-c*B17/X-b*B16))
check('4.22 repaired',kerr(kp-b*(B16-r2)-target))
# 2312.08909v2 (4.32)-(4.34), M2 dictionary and F=-log Z.
h=S.Symbol('s')
local=2*(c*h*h+6*(1+2*h)*b)/(1+h)**2
CT=-48*(-S.Rational(3,4))*local.diff(h,2).subs(h,0)
check('CT',CT-144*(c-6*b))
errors={'2112.09444 (3.47)':S.factor(old-new),'2403.11823 (4.46)':kerr(stu46-target),
        '2210.16230 (B.16)':kerr(B16-r2),'2210.16230 (4.22)':kerr(kp-target),
        '2210.16230 (B.17)':kerr(B17-weyl.subs(ex)),
        '2312.08909 (4.34) times pi^2':S.factor(192*(6*b-c)-CT)}
for k,v in errors.items():
    assert v!=0
    print(k,v)
finish('integrals',dict(printed_minus_corrected={k:str(v) for k,v in errors.items()},
    variables='D=L^2, q2 and qm2 are squared, atan=atan(a/r). Kerr errors evaluated with L^2=r^2(a^2+3r^2)/(a^2-r^2)',
    angular_W_minus_2S=str(ang),angular_F=str(em),J3=str(J),K=str(K)))
