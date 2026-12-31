"""Integrate by parts before taking moments, then probe the conjugated operator on t^n."""
from sympy.polys.fields import field
from sympy import QQ
K,t,n,x,L,A,W=field('t,n,x,L,A,W',QQ)
c=K.one*3/2
beta=2*x/(1-x)
y=t+2
b=y+beta
# Distributional derivatives conjugated by exp(Wt) t^(2W+n).
def d(f): return f.diff(t)+(W*y+n)*f/t
f=K.one
df=d(f)
r=df/W
delta=d(df)/W**2-2*r+A+x
v=((c+L+beta*W*x)-beta*df)/(x*W*b)
first=W*((beta-t)*delta+4*r-2*x)-4*(r-1)
second=(L-c-beta*W*x)*v+beta*d(v)
operator=-W*t*b*b*(first+second)
independent=(y*b*n*(n-1)+(y*b+4*t*b-t*y)*n-W**2*b*(y**3-x*t*y*y-A*t*b*(t-beta))
               +(c*c-L*L)*t*b/x+2*(L+c)*t/(1-x))
if operator!=independent: raise ArithmeticError(operator-independent)
if independent.subs(t,0)!=2*(beta+2)*(n*n-4*W*W): raise ArithmeticError('indicial roots')
print("Exact Fourier operator on arbitrary t^n and indicial polynomial verified")
print("leading multiplier",(-W*t*b*b))
