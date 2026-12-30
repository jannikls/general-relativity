"""Reconstruct smoothed stationary coefficients directly from Table 1 and (3.10)-(3.20)."""
import os,sys
os.environ['SYMPY_GROUND_TYPES']='python'
from sympy import symbols, Rational as R, factor, expand, Poly, solve, cancel, diff
assert 'flint' not in sys.modules
r,j,n,h,p,q,z=symbols('r j n h p q z')
u=j*(j+3)
def smooth(tensor,weight):
    mult=(5*(j-1)*(j+4) if tensor else (j+1)*(j+2))*(2*j+3)/6
    lower=2 if tensor else 0
    summand=expand(mult*weight)
    # Discrete antidifference F(n)-F(n-1) = summand(n), F(lower-1)=0
    b=symbols('b:9')
    F=sum(b[i]*n**i for i in range(len(b)))
    c=Poly(expand(F-F.subs(n,n-1)-summand.subs(j,n)),n).all_coeffs()
    G=F.subs(solve(c+[F.subs(n,lower-1)],b,dict=True)[0])
    avg=expand((G+G.subs(n,n-1))*r*r/768)
    return factor(Poly(avg,n,domain='QQ(r)').rem(Poly(n*(n+3)-12/r+(-8 if tensor else 2),n,domain='QQ(r)')).as_expr())
spec=[(1,(36-r*(u-8))/8),(1,(12-r*(u-10))/8),
      (0,(36-r*(u+2))/8),(0,(432-240*r+r**2*(u**2-4))/32),
      (0,(12-r*(u+2))/8),(0,(144-144*r+r**2*(u**2-8*u-20))/32)]
f,b,l,m,c,d=[smooth(*s) for s in spec]
for name,v in zip('fb lmcd'.replace(' ',''),(f,b,l,m,c,d)):print(name,v)
b0=5*(r+3)*(6-r)*(2*r+3)/3456
d0=(r-6)*(13*r-18)/1536
print('b gap',factor(b-b0),'d gap',factor(d-d0))
print('alternates',factor(smooth(1,(12-r*(u-8))/8)-b0),factor(smooth(0,(144-144*r-r**2*(u**2-8*u-20))/32)-d0))
def eq(x):
    assert cancel(x)==0,x
eq(b-b0-5*r*(r+3)*(5*r+12)/4608)
eq(d-d0+(31*r**2+102*r-108)/768)
eq(smooth(1,(12-r*(u-8))/8)-b0)
eq(smooth(0,(144-144*r-r**2*(u**2-8*u-20))/32)-d0)
eq(f-5*(r+3)*(63+27*r-r*r)/1728)
eq(l-(r+21)/192)
eq(m-(756-312*r-41*r*r)/1536)
eq(c-(6-r)/384)
alpha,beta=-R(1,2),R(1,6)
T=3*h-((3*alpha+1)*r-3)*p
D=((3*beta+1)*r-3)**2
S=2*h+(3-(3*beta+2)*r)*p+D*q
U=f*p-2*r*b0*q
k=2*r*d0
L=4*h-2*r*p
N=l*p+m*q-S*(L-U/T)
a=R(18,13)
res=[cancel(N.subs(r,x)/diff(k,r).subs(r,x)) for x in (0,a,6)]
e1=7*(13*h*p/27+h*q/2+2*p*p/3+13*p*q/6)/(h+p)-256*h*(9*q+3*p+2*h)/9
e2=(46328*h*q/2535-400489*h*p/3510+14837*p*p/2535-2468992*p*q/32955+456000*q*q/28561)/(16*p+13*h)+256*(13*h-9*p)*(72*q-39*p+169*h)/7605
e3=(73*h*p/10-18*h*q/5-207*p*p/5+594*p*q/5)/(2*p+h)-512*(h-3*p)*(18*q-6*p+h)/15
for i,e in enumerate((e1,e2,e3)):print('residue difference',i+1,factor(res[i]-e))
for E,F in zip(res,[e1,e2,e3+256*(h-3*p)*(h-6*p+18*q)/15]):eq(E-F)
den=13824*h*(h+p)-63*(3*h+13*p)
printed=7*p*(13*h+18*p)+768*h*(2*h*h-5*h*p-3*p*p)
eq(den*solve(res[0],q)[0]/2-printed+3072*h**3)
H=solve(T,h)[0]
Q=solve(S.subs(h,H),q)[0]
V=diff(T,r)+p*diff(T,h)+q*diff(T,p)
sub={h:H,p:p,q:Q}
B=factor((U*D/k/V).subs(sub))
gam=factor((p/2+(6-2*r)*q-D*(l*p+m*q)/k).subs(sub)/V.subs(sub))
print('h,q',H,Q,'beta-1',factor(B-1))
pol=Poly(cancel(B-1).as_numer_denom()[0],r)
assert pol.count_roots(2,6)==2
for (lo,hi),mult in pol.intervals(eps=R(1,10**70),inf=2,sup=6):
    assert mult==1
    print('crossover',lo.evalf(55),'gamma',gam.subs(r,lo).evalf(20))
print('alternate k positive root',max(solve(d,r)).evalf(20))
print('lambda6',factor(diff(res[2],q)))
