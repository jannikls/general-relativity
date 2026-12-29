import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Exact check of the frame projections used to correct the coordinate solver.
Keep the off-shell background terms when perturbing the projecting vectors.
"""
from pathlib import Path
import sympy as S
a,b,r,q,v,s,A,B,D,J,H,F,K,L,W,V,h,f,k,l,w,u=S.symbols('a b r q v s A B D J H F K L W V h f k l w u')
z=b*r/a
p=1+q
G=1/(1-v*v)
gam=S.sqrt(G)
dy=G*J
dv=W/G
e0=z*D+v*(D-2)+p*((1+v*z)*dy+z*B+v*A+2*v)
m0=(z+v)*dy+A+v*z*B+q/p*(v*z*D+D-2)
bg0=-G*(e0+p*v*m0)
bg1=G*(v*e0+p*m0)
t0=z*(s*L+l)+z*D*H/2-F*(D-2)
t1=l-H*(D-2)/2
r0=z*(s*W+w)+(z*H/2-F)*dy
r1=w-H*dy/2
a1=-(h+A*H)/2
b1=z*((s+B)*H+h)/2-f-A*F
E=t0+v*t1+dv*(D-2)+p*(v*r0+dv*z*dy+r1+b1+v*a1+dv*A-2*F+z*(s*K+k)+v*(k-H)+2*dv-6*b*V/gam)
M=r0+v*r1+dv*dy+a1+v*b1+z*B*dv+q/p*(v*t0+dv*z*D+t1)
T=(z+v)*u+(s*z+v+q*(z*D+v*(D-2))/p)*V-b*(gam*((1+v*v)*H+2*v*F)/2-L*q/(p*gam))
e=[S.sympify(row.split(' ',2)[2]) for row in Path('raw.log').read_text().splitlines() if row.startswith('Euler')]
test=[
    -b/a*e[0]-v*e[1]-(H/2+v*W)*bg0-(W-v*H/2-F)*bg1-(L+v*W)*e0-E,
    v*b/a*e[0]+e[1]+(W+v*H/2)*bg0+(v*W-H/2-v*F)*bg1-p*(L+v*W)*m0-p*M,
    b*e[2]/(r*gam)-V*e0-p*T,e[3]]
for i,expr in enumerate(test):
    val=S.expand(S.together(expr).as_numer_denom()[0])
    if S.factor(val)!=0: raise ValueError((i,S.factor(val)))
    print('PASS raw fluid projection',i)
print('Missing from original delta(e0 rapidity) =',z*H*dy/2)
print('Missing from original scaled force = (x-1)*B_scaled*dv_scaled*q')
