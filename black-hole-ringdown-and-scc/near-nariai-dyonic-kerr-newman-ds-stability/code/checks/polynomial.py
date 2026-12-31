"""Independent exact ring calculation from S7–S9. No submitted checker imports."""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from pathlib import Path
from fractions import Fraction
import os
R,r,E,u,v,w,z,L=ring("r,E,u,v,w,z,L",QQ)
rows=[]
N=[R.zero]*4
for line in Path('modes/intertwiner.tsv').read_text().splitlines()[1:]:
    i,*p,c=line.split()
    c=Fraction(c)
    c=QQ(c.numerator,c.denominator)
    t=tuple(map(int,p))
    rows.append((int(i),t,c))
    N[int(i)]+=R.term_new(t,c)
assert len(rows)==1153
def conj(a):
    return R.from_dict({t:c*(-1)**(t[4]+t[5]) for t,c in a.items()})
adj=[N[3],-N[1],-N[2],N[0]]
assert [conj(n) for n in N]==adj
def mul(A,B):
    a,b,c,d=A
    x,y,z,t=B
    return [a*x+b*z,a*y+b*t,c*x+d*z,c*y+d*t]
def det(A): return A[0]*A[3]-A[1]*A[2]
b=1+u
f=b-v*v
m=E*b
D=(r*r+E*u)*(m-f*r*r)+m*(1-2*v*r)
K=(m*w+f*z)*(r*r-E)+(u*m+E*f)*z
P=r*r-E
nu=v*r-1
F=L*P+v*E-r
B=[R.one,R.zero,nu,P]
def operator(s):
    G=3*(v*(r*r+E)-2*r)/2-2*s*z*nu
    C=m*((D.diff(r)/2+s*K)*P-3*r*D+2*s*z*D)
    raw=[C,m*m*(G-F),-m*D*(G+F),-C]
    # Compute transformed matrix by exact polynomial division, without taking it on faith.
    rhs=[x-m*P*D*y.diff(r)+m*r*D*y for x,y in zip(mul(raw,B),B)]
    A=[x.exquo(m*P*P) for x in mul([P,R.zero,-nu,R.one],rhs)]
    assert A[0]+A[3]==0
    assert A[0]==(m*b+E*(u-1)*v*v/2)*r-m*v/2-m*L*nu+s*(m*P*w-(m*u+f*r*r)*z)
    assert A[1]==m*((E*v+3*r*r*v-4*r)/2-L*P-2*s*z*nu)
    assert A[2]==(-3*u*v*m+f*v*r*r-4*f*r)/2+L*(m*u+f*r*r)-2*s*m*nu*w
    return A
A=operator(1)
Ac=operator(-1)
assert list(map(conj,A))==Ac
for M,U,V in [(N,A,Ac),(adj,Ac,A)]:
    assert all(D*t.diff(r)-D.diff(r)*t+a==b1 for t,a,b1 in zip(M,mul(M,U),mul(V,M)))
d=det(N)
assert D*d.diff(r)==2*D.diff(r)*d
q=(8*m*(P*nu*(N[0]-N[3])+P*P*N[2]-nu*nu*N[1])-P*K*(D.diff(r)**2-4*K**2)).exquo(D)
print('triangular, reversal, conservation, endpoint quotient terms',len(q))
assert len(q)==204
# r=0. Reuse formal r as n, w,z as iW,iZ. No i remains in the real determinant.
T=[R.zero]*4
for i,t,c in rows:
    a,h,j,k,s,l,o=t
    if a: continue
    assert s+l+o<=3
    T[i]+=R.term_new((3-s-l-o,h,j,k,s,l,0),c)
y=v*r
t=y*y
g=3*y-2
p=r*r # p in this script denotes y^2/v^2
a0=-g*(v*v*(15*y**3-46*t-12*y+24)+16*(2-y)*t)
a1=48-96*y-120*t+296*t*y-93*t*t+p*(128-128*y-224*t)+256*p*p
a2=-16*p*(3*t-8*y+4+16*p)
c=-g*(v*v*(4-9*t)+8*t)+f*(g*(17*t-4)+16*p*(2-y)+8*f*p*g)
X=-16*b*w*z
S=4-4*y-3*t
# E^2 times D3, with H=F0/E and signed substitutions Z^2=-z^2, W^2=-w^2
def cleared(F0):
    A=E*(a0+f*a1+f*f*a2)-128*F0*p*p
    Az=256*F0*p*u
    J=256*F0*p*(4*F0*p-E*u*b*S)
    return (E*E*(c*c+X*X*(12-12*y-5*t+16*w*z)-256*b*b*w*w*p*(E*(S+16*w*z)+4*p))
            -X*E*(A+Az*z*z)-J*z*z)
lhs=(16384*det(T)).exquo((m*(1+E*u))**2)
assert lhs==cleared(f)
print('uncancelled terms',len(det(T)))
assert len(det(T))==672
# Negative control substitutes hq=f/(b E). Clear b^2 independently.
bad=b*b*lhs-(b*b*cleared(R.zero)+b*(cleared(f)-cleared(-f))/2+(cleared(f)+cleared(-f))/2-cleared(R.zero))
assert bad
print('D3 real terms',len(lhs),'old residual terms after clearing b^2',len(bad))
print('POLYNOMIAL-OK')
