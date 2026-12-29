"""Frame, curvature normalization, recurrence and horizon tests."""
__author__ = "Jannik Schilling"
from pathlib import Path
import sympy as sp
import qqnm_covariant as c
from reduce_source import reduce_all, prove

def frame_tests():
    r,D,Z,B,G=c.r,c.D,c.Z,c.B,c.G
    tests=[sum(c.dual[i][k]*c.frame[j][k] for k in c.I)-int(i==j) for i in c.I for j in c.I]
    def curvature(a,b,i,j):
        return c.d(i,c.conn(j,b,a))-c.d(j,c.conn(i,b,a))+sum(
             c.conn(j,b,k)*c.conn(i,k,a)-c.conn(i,b,k)*c.conn(j,k,a)
             -c.bracket(i,j,k^1)*c.up[k]*c.conn(k,b,a) for k in c.I)
    tests += [sum(curvature(a,b,a,j) for a in c.I) for b in c.I for j in c.I]
    mu=-D/(2*Z*B)
    mub=-D/(2*Z*G)
    def derivative(f,p,q):
        return c.d(1,f,1)-(p*(mu+(r-1)/(2*Z))+q*(mub+(r-1)/(2*Z)))*f+mub*f
    # minus of h(+---) for the -+++ extraction, angular legs scaled by sqrt(2)
    h=c.metric(False)[3][3]
    weyl=derivative(derivative(h,-2,2),-3,1)/4
    f=c.R*c.S
    for _ in range(4): f=c.diff(f,0)+(c.K+4*(r-1))/D*f
    tests.append(weyl-D**4/(32*B**4)*f)
    for k,(v,_) in enumerate(reduce_all(tests)):
        if v: raise ArithmeticError(('frame identity',k,len(v)))
    print('dual, Kerr vacuum and ORG Hertz-to-Psi4 identity exact')

def radial():
    z,b,W,P,L,j,n=sp.symbols('z b W P L j n')
    r=1+b*(1+z)/(1-z); D=4*b*b*z/(1-z)**2
    K=2*b*P+(r*r-(1+b)**2)*W
    dz=(1-z)**2/(2*b)
    q=W+(-1+2*W)*(1-z)/(2*b)-j*2*(r-1)/D-P*dz/z
    T=D*dz**2
    U=D*dz*(sp.diff(dz,z)+2*q)+(j+1)*2*(r-1)*dz
    V=D*(dz*sp.diff(q,z)+q*q)+(j+1)*2*(r-1)*q+(-K*K-2*j*(r-1)*K)/D+4*j*W*r-L
    for value,target in zip((T,U,V),(z*(1-z)**2,
            1-j-2*P+(4*P+4*W*(1+b)-4)*z+(-2*P-4*W+j+3)*z*z,
            -8*P*W*(1+b)+2*P+2*W*(1+b)-j-1-L+z*(8*P*W-2*P-4*W*j-4*W+j+1))):
        if sp.cancel(value-target): raise ArithmeticError('pullback')
    T,U,V=[sp.cancel(t.subs({b:1,P:2*W})) for t in (T,U,V)]
    for k,target in zip((1,0,-1),((n+1)*(n+1-j-4*W),-2*n*n+(16*W-2)*n-32*W**2+8*W-j-1-L,
                                 n*n+(j-8*W)*n+16*W**2-4*j*W)):
        row=(n+k)*(n+k-1)*T.coeff(z,2-k)+(n+k)*U.coeff(z,1-k)+V.coeff(z,-k)
        if sp.expand(row-target): raise ArithmeticError('recurrence')
    print('radial pullback and Schwarzschild recurrence exact')

