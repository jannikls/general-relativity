"""Contract four-dimensional Gaussian null Ricci on a cut from arbitrary metric jets.
All functions of v,x are arbitrary at the evaluation point. No asymptotic law is used.
"""
import sympy as s
import functools
idx=range(4)
v,r,x,ph=s.symbols('v rho x phi')
coords=(v,r,x,ph)
k,U,V,E,F,G,H,J,K=[s.Function(z)(v,x) for z in 'k U V E F G H J K'.split()]
M=s.Matrix([[-2*r*k,1,-2*r*U,-2*r*V],[1,0,0,0],[-2*r*U,0,E+r*H,F+r*J],[-2*r*V,0,F+r*J,G+r*K]])
q=M[2:,2:].subs(r,0);qi=q.inv()
inv=M.subs(r,0).inv()
def cut(t):return t.subs(r,0)
@functools.cache
def chris0(l,i,j):
    return (M[l,j].diff(coords[i])+M[l,i].diff(coords[j])-M[i,j].diff(coords[l]))/2
@functools.cache
def chris(l,i,j):
    return sum(inv[l,m]*cut(chris0(m,i,j)) for m in idx)
def dchris(k,l,i,j):
    dinv=-inv*cut(M.diff(coords[k]))*inv
    return sum(dinv[l,m]*cut(chris0(m,i,j))+inv[l,m]*cut(chris0(m,i,j).diff(coords[k])) for m in idx)
rvp=sum(dchris(i,i,0,3)-dchris(3,i,0,i) for i in idx)+sum(chris(i,i,j)*chris(j,0,3)-chris(i,3,j)*chris(j,0,i) for i in idx for j in idx)
B=qi*q.diff(v)/2
theta=s.trace(B)
div=B[0,1].diff(x)+s.trace(qi*q.diff(x))/2*B[0,1]
assert s.cancel(rvp-(V.diff(v)+theta*V+div))==0
print('PASS R_vphi = (d_v + theta) Omega_phi + (det q)^(-1/2) d_x[(det q)^(1/2) K^x_phi]')
a,h,b=[s.Function(z)(v,x) for z in ['area','stretch','beta']]
p=1-x*x
metric=a*s.Matrix([[s.exp(h)/p+p*s.exp(-h)*b*b,p*s.exp(-h)*b],[p*s.exp(-h)*b,p*s.exp(-h)]])
assert s.simplify(metric.det()-a*a)==0
val=(metric.inv()*metric.diff(v)/2)[0,1]
assert s.simplify(val-p*p*s.exp(-2*h)*b.diff(v)/2)==0
print('PASS K^x_phi = (1-x^2)^2 exp(-2 stretch) d_v beta / 2')
e,z=s.symbols('epsilon z')
assert s.expand(s.series(s.exp(-2*e*h)*(e*b.diff(v)+e*e*z),e,0,3).removeO()).coeff(e,2)==z-2*h*b.diff(v)
print('PASS coefficient at order two is beta2_dot - 2 stretch1 beta1_dot')
