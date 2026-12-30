"""Generate integer monomials by Koszul's formula, without the target's table."""
import os
os.environ['SYMPY_GROUND_TYPES']='python'
import sympy as S
from itertools import product
from pathlib import Path
x,s,q,h=S.symbols('x s q h',real=True)
p=1-x**2
y=S.sqrt(p)
R=1+s**2
G=1+s**2*x**2
a=s**2*x*y/G
idx=range(4)
g=(-1,1,1,1)
C=S.MutableDenseNDimArray.zeros(4,4,4)
# d theta^k evaluated on frame vectors i,j, times sqrt(Gamma).
for k,i,j,d in [(0,1,0,1),(0,2,0,a),(1,2,1,a),(3,2,3,-x/y-a),(3,1,0,2*s*y/G)]:
    C[i,j,k]=-d*g[k]
    C[j,i,k]=d*g[k]
conn=[S.Matrix(4,4,lambda j,k:-S.Integer(g[k])*(C[i,j,k]-C[j,k,i]+C[k,i,j])/2) for i in idx]
assert conn[2]==S.zeros(4)
records=[]
for zero,m in enumerate([2+q,0]):
    D=[-2*S.I*s*m/R,-h-S.Rational(1,2),0,S.I*m*G/(R*y)]
    unit=S.eye(4)
    V=sum((g[i]*(conn[i]+D[i]*unit)**2 for i in idx),S.zeros(4))+conn[1]+D[1]*unit+S.diag(*[-1,-1,1,1])*(1-s*s)/G
    # Algebraic regular weights on the two helicities. The common
    # (1-x^2)^((m-1)/2) cancels from the similarity transformation.
    f,u,v=(1,y,y) if zero else (y,1-x,1+x)
    T=S.Matrix([[S.I*f,0,0,0],[0,f,0,0],[0,0,u,v],[0,0,S.I*u,-S.I*v]])
    # Log derivatives of the actual four weights
    dr=[S.diff(t,x)/t-(0 if zero else (m-1)*x/p) for t in (f,f,u,v)]
    V=T.inv()*V*T+S.diag(*[S.cancel((p*r).diff(x)+p*r*r) for r in dr])
    for i,j in product(idx,repeat=2):
        N=S.cancel(S.together(4*R**2*G**2*V[i,j]))
        poly=S.Poly(N,x,s,q,h,domain='ZZ')
        for (u,v,w,r),val in poly.terms():
            if val:
                assert u<=6 and v<=8 and w<=2 and r<=2
                records.append((zero,4*i+j,u,v,w,r,int(val)))
print('Koszul coefficients',len(records))
Path('frame.inc').write_text(''.join('{'+','.join(map(str,row))+'},\n' for row in records))
