"""Independent chamber integration for the activation split via exponential divided differences."""
from flint import acb as C
from independent import R,ctx,product,rd,lru_cache,fac,M,err,defaultdict,out
# Divide each unit square on the torus of periods 3 into two triangles.
# The boundaries of the ordering of rotated real traces are integer lines.
tri=[]
def realtrace(i,j):
 return sum((R(2*k)/9).cos_pi() for k in (i,j,-i-j))/3
for i,j in product(range(3),repeat=2):
 for t in (1,2):
  u=(i,j+1);v=(i+1,j);w=(i+t-1,j+t-1)
  a=[realtrace(3*(i+k)+t,3*(j+k)+t) for k in range(3)]
  if a[0]<a[1] and a[0]<a[2]:tri.append([u,v,w])
assert len(tri)==6
print('chambers',tri)
@lru_cache(None)
def dd(a):
 if a[0]==a[-1]:
  return C(0,R.pi()*2*a[0]/3).exp()/fac(len(a)-1)
 return (dd(a[1:])-dd(a[:-1]))/C(0,R.pi()*2*(a[-1]-a[0])/3)
@lru_cache(None)
def freq(i,j):
 return sum(dd(tuple(sorted(i*x+j*y for x,y in vs))) for vs in tri)/3
def mult(a,b):
 z=defaultdict(int)
 for (i,j),x in a.items():
  for (p,q),y in b.items():z[i+p,j+q]+=x*y
 return z
weights=[(1,0),(0,1),(-1,-1)]
tr={v:1 for v in weights+[(-x,-y) for x,y in weights]}
p={(0,0):1}
for (x,y),(i,j) in zip(weights,weights[1:]+weights[:1]):
 p=mult(p,{(0,0):2,(x-i,y-j):-1,(i-x,j-y):-1})
m=[]
for n in range(25):
 z=sum(c*freq(*k) for k,c in p.items())/6**(n+1)
 assert z.imag.contains(0)
 m.append(z.real);p=mult(p,tr)
assert m[0].contains(1) and m[2]<M[2] and -m[1]>R('.210')
print('min moments',out(m[1]),out(m[2]))
b=R('.507')
def phi(a,x):
 return sum(w*x**n/fac(n) for n,w in enumerate(a[:25]))+err(2*abs(x)**25/fac(25))
A=(phi(M,b)-phi(m,b))/b
V=(phi(M,2*b)-2*phi(M,-b)+(phi(m,2*b)+2*phi(m,-b))/3)/b**2
print('mean and square',out(A),out(V))
assert max(A,-m[1])<R('.21255') and max(V,M[2]+m[2])<R('.1145')
print('PASS',ctx.prec)
