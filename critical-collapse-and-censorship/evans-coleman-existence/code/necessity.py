"""Reverse the on-shell substitution. Check full rank and the trace-zero sound pivot."""
import os,sys
os.environ['SYMPY_GROUND_TYPES']='python'
from pathlib import Path
assert __debug__
controls=Path(__file__).resolve().parent/'equations'
sys.path.insert(0,str(controls))
text=(controls/'tensor.py').read_text()
exec(compile(text[:text.index('def conservation(')],'tensor.py','exec'))
sub,*_=raw()
rows=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
# Scalar and angular-gradient harmonic coefficients taken separately.
amplitudes=[Y,Y,Y2,Y,Y2,Y]
res=s.Matrix([s.cancel((G(i,j)-stress(i,j))/y) for (i,j),y in zip(rows,amplitudes)])
assert not any(f.has(Y,Y2,Y3,H,J) for f in res)
jets=s.Matrix([Pt,Ctt,Ktt,B,O,A])
M=res.jacobian(jets)
delta=jets-jets.xreplace(sub)
check('radial-angular row first',res[4]-R*delta[0]/2)
check('six residuals after differentiating first row',*(res.subs(Ppt,sub[Ppt])-M*delta))
check('necessity determinant',M.det()+D**3*R**2*g**2/4)
assert M[:4,:].col_join(M[5:,:]).rank()<6
print('PASS loss of radial-angular row destroys six-jet recovery')
from scaled import equations
t,a,h,n,l,H,da,dN,L,lam=s.symbols('t a h n l H da dN L s')
q=s.Rational(1,3)
m=t*n-2*(1+q*a)/(1+q)
l=1-a+m-q*t*n
x=s.symbols('k u c v p')
arg=[((lam+i)*l-lam)*f for i,f in zip((L,L,L+2,L+2,L+1),x)]
r=equations(L,q,lam,t,a,h,n,m,l,H,da,dN,*x,*arg)
S=(r[1]+2*q*t*a*r[4]).subs(t,1)
check('sonic nonzero trace slope',S.diff(x[1])-2*(1-a)*(1-lam))
check('sonic rank at s=1 for every degree',S.diff(x[3]).subs(lam,1)-2*(a+3)/9)
print('PASS characteristic trace zero does not erase the compatibility row')
