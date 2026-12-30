"""Coordinate-level variation of the mixed odd Ricci rows, independent of the frame calculation."""
import os
os.environ['SYMPY_GROUND_TYPES']='python'
from sympy import symbols,Matrix,Rational,diff,expand,factor,cancel
from functools import lru_cache
assert __debug__
t,z,u,v=symbols('t z u v')
x=t,z,u,v
r,a,b,r00,r01,r11,J=symbols('r a b r00 r01 r11 J')
def jet(base,a,b,c,d,e):
    return base+t*a+z*b+(t*t*c+2*t*z*d+z*z*e)/2
def q(f):return f.subs({w:0 for w in x}) if hasattr(f,'subs') else f
def ok(w):assert cancel(w)==0,factor(w)
R=jet(r,a,b,r00,r01,r11)
# Orbit conformal coordinates with vanishing first derivatives at the point.
H=1+jet(0,0,0,*symbols('h00 h01 h11'))
sn,cs,S,T=symbols('sn cs S T')
sin=sn+u*cs-u*u*sn/2
# S_phi=sin(theta)*Y_theta, S'=-J sin(theta)*Y.
angular=S+T*u+(cs*T/sn-J*S)*u*u/2
k0=jet(*symbols('k0 k00 k01 k000 k001 k011'))
k1=jet(*symbols('k1 k10 k11 k100 k101 k111'))
g=Matrix.diag(-H,H,R*R,R*R*sin**2)
h=Matrix.zeros(4)
for i,k in enumerate([k0,k1]):h[i,3]=h[3,i]=k*angular
A=range(4)
@lru_cache(None)
def metric(linear,index):
    m=(g,h)[linear]
    for j in index:m=m.diff(x[j])
    return m.applyfunc(q)
inv=metric(0,()).inv()
@lru_cache(None)
def inverse(linear,index):
    if not index:
        if not linear:return inv
        return -inv*metric(1,())*inv
    if not linear:return -inv*metric(0,index)*inv
    w=inverse(1,())
    return -w*metric(0,index)*inv-inv*metric(1,index)*inv-inv*metric(0,index)*w
@lru_cache(None)
def ga(i,j,k,lin=0,D=()):
    res=0
    for p in range(lin+1):
        for d in range(len(D)+1):
            V=inverse(p,D[:d])
            def der(a,b,c):return metric(lin-p,D[d:]+(a,))[b,c]
            res+=sum(V[i,l]*(der(j,l,k)+der(k,l,j)-der(l,j,k)) for l in A)
    return res/2
def ric(j,k,lin=0):
    y=sum(ga(i,j,k,lin,(i,))-ga(i,j,i,lin,(k,)) for i in A)
    return y+sum(ga(i,i,l,p)*ga(l,j,k,lin-p)-ga(i,k,l,p)*ga(l,j,i,lin-p)
                 for i in A for l in A for p in range(lin+1))
ang=sn**2*(1+a*a-b*b-r*(r11-r00))
ok(ric(3,3)-ang)
F=R**4*(diff(k0/R**2,z)-diff(k1/R**2,t))/H
for i,k in enumerate([k0,k1]):
    residual=ric(i,3,1)-ang*q(k)*S/(r*r*sn*sn)
    ok(2*r*r*residual-S*((J-2)*q(k)-q(diff(F,x[1-i]))))
print('PASS odd mixed Ricci rows in conformal coordinates, including the undivided dipole')
M,D=symbols('M D') # D is 4 pi (rho-p)
w=jet(*symbols('f f0 f1 f00 f01 f11'))
y=R*w
operator=q((R**4*(diff(diff(y,z)/R**2,z)-diff(diff(y,t)/R**2,t))/H-(J-2)*y)/R**3)
expect=q(diff(w,z,2)-diff(w,t,2)-(J/r**2-6*M/r**3+D)*w)
ok(expand(operator-expect).subs(r11,r00+2*M/r**2-D*r).expand().subs(b*b,1+a*a-2*M/r))
print('PASS curl reconstruction and axial potential for all J')
