"""Exact checks for the two angular kernels. Requires SymPy."""
import sympy as sp
from math import comb
from fractions import Fraction as Q
from pathlib import Path
x,k=sp.symbols('x k')
for d in (0,8):
    for lam in (0,1):
        f=(1-x)**4*(1-lam*k*x*x/2)/(1-k*x*x)**d
        pol=sp.Poly(sp.cancel((sp.diff(f,x,2)-x*sp.diff(f,x,3))*
                              (1-k*x*x)**(d+3)/(1-x)),x,k)
        assert pol.degree(x)<=9 and pol.degree(k)<=4
        def beta(r,t):
            return sum(val*sp.Rational(comb(r,i)*comb(t,j),4**j*comb(9,i)*comb(4,j))
                       for (i,j),val in pol.terms())
        b=[[beta(r,t) for t in range(5)] for r in range(10)]
        m=min(map(min,b))
        assert m>0
        print('d',d,'lambda',lam,'minimum',m)
        print('r  beta[r,0..4]')
        for r,row in enumerate(b):
            print(r,*row)
def moment(j,h):
    return h**(2*j+2)/((2*j+2)*comb(2*j+6,4))
def kernel(J,H,y,h):
    return sum((-1)**j*comb(J-H,j)*comb(J+H+j,j)*
               (moment(j,h)-moment(j+1,h)/(2*y))/y**j
               for j in range(J-H+1))
h=Q(1,2)
a,b,c,f=[moment(j,h) for j in range(4)]
A,C=a-b/2,b-c/2
print('a b c f A C',a,b,c,f,A,C)
assert 18*c==b and 38*C>A>37*C
assert 38*f*8/(9*c*7)<Q(1,2)
assert (1-Q(1,256))**4>Q(1,2)
wide=kernel(64,0,1,h)
slim=kernel(64,0,1,h/16)
print('J64 finite sign',wide-slim)
assert wide-slim<0<wide
count=0
for y in (Q(1),Q(5,4),Q(2),Q(15),Q(100),Q(1000)):
    for H in (0,4):
        for J in range(H,81,1 if H else 2):
            act=kernel(J,H,y,h)
            n=(J*(J+1)-H*(H+1))/y
            assert act>0 and y*y*act>=A-C*n
            if y*y*act==A-C*n: print('equality y H J',y,H,J)
            count+=1
print('additional rational spot checks',count)
print('PASS')
