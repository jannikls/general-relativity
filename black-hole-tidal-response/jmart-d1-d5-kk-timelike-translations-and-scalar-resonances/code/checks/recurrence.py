if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Verify the radial recurrence by applying the differential equation to
one generic summand. Check also its Kerr specialization in horizon units."""
import sympy as s
def check(label,x):
    if s.cancel(x)!=0: raise ValueError(label)
    print(label,'OK')
M,w,L,m,r,a=s.symbols('M w L m r a')
p=-s.I*((M+1)*M*w-a*m/2)
h=s.I*((M-1)*M*w-a*m/2)
kerr=(((r+M)**2+a**2)*w-a*m)**2/(r**2-1)-a*a*w*w+2*a*m*w-L
reduced=w*w*(r*r+4*M*r+7*M*M)-2*p*p/(r-1)+2*h*h/(r+1)-L
check('spin-0 Kerr radial potential modulo M^2-a^2=1',
      s.rem(s.cancel(kerr-reduced).as_numer_denom()[0],a*a-M*M+1,a))
y,k,j,p,h,b,K=s.symbols('y k j p h b K')
R=(1+y)/(1-y)
d=(1-y)**2/2
U=j+b/(R+1)+(p+k)*d/y
V=-j**2*(R**2+4*(b+1)/(2*j)*R+K)-L-2*p*p/(R-1)+2*h*h/(R+1)
# divide by exp(jr)(r+1)^b y^(p+k), not by a coefficient of the series
result=(R*R-1)*(d*s.diff(U,y)+U*U)+2*R*U+V
q=p-b-1
T=1+2*p
A=1+T
B=4*j-2*(1+p+q)
F=b*(1+2*p)-p*p+2*j*(2*p-b)+h*h-(K+1)*j*j-L
H=q*q-h*h
check('all three row coefficients for both geometries',result-((k-1)**2+A*(k-1)+T)/y-(-2*k*k+B*k+F)-y*((k+1)**2+2*q*(k+1)+H))
check('minimal-root cancellation',B+A+2*q-4*j)
