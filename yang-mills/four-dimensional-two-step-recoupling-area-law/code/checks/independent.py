"""Independent Arb route. Run in a remote job root with A and B side by side."""
from flint import arb as R,ctx
from math import factorial as fac
from collections import defaultdict
from functools import lru_cache
from itertools import product,combinations_with_replacement
from pathlib import Path
import re,sys
ctx.prec=int(sys.argv[1])
print('precision',ctx.prec)
def out(x):return x.str(25)
def num(x):return int(x.unique_fmpz())
def ceil(x):return num((x*10**12).ceil())
def floor(x):return num((x*10**12).floor())
def check(name,x,expect):
 print(name,out(x));assert floor(x)==expect,(name,x,expect)
def rd(p):return Path(p).read_text()
def err(x):return R(0,x.upper())
def c2(b):return 2*b.bessel_i(1)/b
def u(b,n=1):return b.bessel_i(n+1)/b.bessel_i(1)
def dot(a,b):return sum(i*j for i,j in zip(a,b))
def c3moments():
 # Weyl constant term via exact unrestricted triangular lattice walks.
 # The alternating sum fixes one of the two permutations by Weyl symmetry.
 v={(0,0):1}
 for n in range(89):
  x=lambda a,b:v.get((a,b),0)
  yield R(x(0,0)-2*x(1,-1)-x(2,-2)+2*x(3,3))/6**n
  w=defaultdict(int)
  for (i,j),k in v.items():
   for a,b in [(1,0),(0,1),(-1,-1),(-1,0),(0,-1),(1,1)]:w[i+a,j+b]+=k
  v=w
M=list(c3moments())
assert M[0]==1 and abs(M[2]-R(1)/18)<R('1e-50') and abs(M[3]-R(1)/108)<R('1e-50')
def c3(b,k=0):
 assert abs(b)<8
 return sum(M[j+k]*b**j/fac(j) for j in range(88))+err(2*abs(b)**88/fac(88))
def polymer():
 a=R(421).sqrt()-20
 kp=a/21*(-a).exp()/(1+a/21)**20
 fp=R(40)**40/41**41
 check('KP',kp,9025968618);check('FP',fp,9083673748)
 for C,lo,alt in [(c2,8995,9052),(c3,8987,9044)]:
  def t(i):
   b=R(i)/10**6
   return b.exp()/C(b)-1
  assert t(lo)<kp<t(lo+1) and t(alt)<fp<t(alt+1)
 print('4 polymer brackets OK')
def two():
 # Alternative, higher order quadrature. Quadrature error from first potentially inexact degree 96.
 b=R('.61');F=u(b)
 def black(x,d,k):
  assert x<R('.11')
  z=R(0)
  for i in range(1,49):
   h=2*x*(R(i)/49).cos_pi()
   z+=2*(R(i)/49).sin_pi()**2/49*(1-x*x)**d/(1+x*x-h)**(2*k)/(1+x*x+h)**(2*(d-k))
  return z+err(2*12**d*(2*x)**96)
 rho=lambda b:c2(2*b)/c2(b)**2
 G=rho(b)**24*rho(2*b)**8*black(u(2*b)**2,4,4)**2/(1-u(4*b)**4)
 P=[black(F**2,6,k) for k in range(7)]
 K=R(0)
 for signs in product([-1,1],repeat=7):
  h=R(1)
  for v in (0,3,5,6):
   j=sum((1+signs[(v^(1<<d))//2])//2+(1+signs[(v^(1<<d))//2]*signs[4+d])//2 for d in range(3))
   h*=P[j]
  K+=h/128
 den=1+(K-1+2*F**4)*G+12*F**4
 t=(1-(1-R(40)/3*(b/4)**2).sqrt())/(R(20)/3*b/4)
 return t,R(1),F,den,1+3*u(6*b,2)**3
def three():
 b=R('.507');m,V,r=map(R,('.21255','.1145','.0585'))
 assert c3(b,1)/b<r and c3(b)-1<b/12 and V<36*r*r
 v=c3(8*b)/c3(4*b)**2-1
 for d in range(1,5):
  assert c3(2*d*b)<2*c3(d*b)
  if d<4:assert (6-d)*(c3(2*d*b)/c3(d*b)**2-1)<2*v
 W=V-R('.21')**2;U=W-R(1)/18
 J=(18*r)**2*M[3]+36*r*(M[4]*U).sqrt()+U
 assert J<W
 res=lambda h:c3(2*h)-2*c3(h)+1-2*h*c3(h,1)+h*h/18
 D=r+(J*v+(W-J)*res(4*b)).sqrt()
 T=(m+D+((m-D)**2+4*m*r*v).sqrt())/2
 den=c3(3*b)**32*(1+((c3(6*b)/c3(3*b)**2-1)/9)**2)**24/c3(b)**96
 return b*T*(b*v/18).exp(),V*(1+v)/T**2,b/18,den,1+8*(res(6*b)/8).sqrt()**3
def compare(g,args):
 t,k,F,den,m=args
 print('group',g,'t,k,F,den,M',*[out(a) for a in args])
 assert t<R('.2') and F<R('.2') and 1<=k and m<2
 r=[]
 for L in range(2,25):
  n=2*L
  c=[(R(2*i)/n).cos_pi() for i in range(n)]
  B=R(0)
  for x,y in product(c,repeat=2):
   # stable decaying root of r^2 - 2 a r + 1=0
   a=(1+5*t**2)/(2*t)-x-y
   z=(1/(a+(a*a-1).sqrt()))**n
   B+=2*(z.log1p()-(-z).log1p()) if g==2 else -k*(-z).log1p()
  Q=(g-1)*B**n
  Y=(g-1)*F**(L*L)*(4/den if L==2 else 1/(g*g*R('2.01')**L*m**(L-1)))
  assert Q<R('.005') and Q<R('.795')*Y
  ratio=Q/(1-Q)/Y
  r.append(ratio);print(g,L,out(ratio))
 assert all(x<r[1] for x in r[:1]+r[2:])
 a=((1+5*t*t)/(2*t)-2).acosh()
 gamma=a-(2*k*(4 if g==2 else 1)*48**2).log()/48
 J=(-4*gamma).exp()/F*(R('2.01')*m*g*g).root(24)
 print('gamma, J',out(gamma),out(J))
 assert J<R('.49') and gamma>R('.6') and (-48*a).exp()<R('.5')
def chord():
 b=lambda s:R(s)/10**6
 r=R('.185');d=R('1.035')*(1+3*u(R('4.16'),2)**2)
 c=lambda a:(r**a+r**(4-a))*d+4*r**4
 p=2*(u(R('1.10'))+R('1.046').log()/R('1.92'))
 rec=4*(64*(1-c(1)**2)**2+56*(1-c(2)**2)**2)+192*(1+3*u(R('1.016'),2)-p*p)**2+32
 check('recovery2',rec,590631012545594)
 logs=rd('A/logs/nodeA.su2').split('bits 512')[0]
 nodes={int(x):R(v)/10**12+768*c2(b(x)).log() for x,v in re.findall('^su2 ([0-9]+) ([0-9]+)',logs,re.M)}
 lower={int(x):R(v)/10**12 for x,v in map(str.split,rd('A/data/lower.txt').splitlines())}
 cells=[]
 for line in logs.splitlines():
  if not line.startswith('cell 2 '):continue
  i,j,z=map(int,line.split()[2:])
  a=max(t for t in nodes if t<=i);h=min(t for t in nodes if t>=j)
  F=lambda t:((h-t)*nodes[a]+(t-a)*nodes[h])/(h-a)
  bound=2*max(F(t)-768*(c2(b(i)).log()+b(t-i)*u(b(i))) for t in (i,j))-lower[i]
  assert z==ceil(bound)
  if z>54300000000:break
  cells.append((i,j,z))
 assert len(cells)==305 and i==1025049 and z==54300889333
 print('chords',len(cells),max(cells,key=lambda x:x[2]),'next',i,j,z)
def area(g):
 # n>=1024 so no finite-window minima enter
 m=R('.006');n=1024;h=2400;k=R(g-1)/g
 ell=lambda n:(-m*n).exp()
 def wide(a,n,h):
  if not a or h<=2*n:return ell(n)
  s=sum(wide(a-1,n*2**i,h)/4**i for i in range(3))
  s+=R(4)/3*(1+R(h)/(12*n))**(a-1)*ell(8*n)/64
  return ell(h)+R(h)/(2*n)*s
 z=-(-wide(2,n,h)).expm1()
 for j in range(7):
  assert 0<z<k
  x=-(-z/k).log1p()
  x=49*x+42*ell(h//2)+8*ell(4*h)+6*wide(1,h//2,4*h)
  z=(-k*(-x).expm1())**4*(6*wide(2,n,4*h)).exp()/(g-1)**3
  n*=2;h*=4
  print('flux',g,j+1,n,h,out(z))
 assert n*m>4 and (1+R(8*h)/(3*n))**2*ell(n)<R('.01')
 s=min(-(1000*z).log(),m*h/2-R(100000).log())/(n*n)
 check('area'+str(g),s,551358 if g==2 else 1129314)
 assert 1000*z<(-R(floor(s))*n*n/10**12).exp() and 100000*ell(h//2)<(-R(floor(s))*n*n/10**12).exp()
def main():
 r=R('-3.57').exp();check('large trigger',2*r.log1p()-(r*r).log1p(),54741090325)
 x=R('.0305');c=R('1.162')
 assert (1+x)/(1-x)*((1+x*x)*(1-x/2+x*x/3)-x*x.log())<c and r*(3*c/44).exp()<x and 3*c*45/44<R('3.57')
 polymer();chord()
 compare(2,two());compare(3,three());area(2);area(3)
 print('PASS')
if __name__=='__main__':main()
