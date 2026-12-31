"""Independent gain integration. Reuses only D-box solver and inertia pivots from the numerical layer."""
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
from flint import arb as B,ctx
from fractions import Fraction as F
import sys,math,os
ctx.prec=int(sys.argv[1])
assert ctx.prec in (256,512)
def q(n): return B(n)/1000000
def ceil6(x): return int((10**6*x).upper().ceil().unique_fmpz())+1
def up(x): return x.upper()
def dn(x): return x.lower()
Y=1-(B(1)/4).cos()
edges=[0,2000,2500,3200,4000,5000,6500,8000,10000,13000,17000,22000,28000,35000,42000,46000,50000]
groups=[0,2000,13000,28000,42000,50000]
sig=[0,20000,40000,60000,80000,100000,125000,150000,180000,210000,250000,300000,360000]
ug=list(range(120000,600000,40000))+list(range(600000,1200000,50000))+list(range(1200000,2000001,80000))
def res(s,a,u):return B(137)/400*B(3).sqrt()*(s+a)*((s+a)*(s+3*a)).sqrt()/u
def shift(s,a,u):return B(201)/100*((s+a)*a/u+s**3/(2*u*u))+B(36)/1000*s*s/u
def plan():
 rows=[]
 for group,(l,h) in enumerate(zip(groups,groups[1:])):
  for x,y in zip(ug,ug[1:]):
   if x<6*h:continue
   a,u=q(h),q(x)
   for i in range(len(sig)-1 if group<2 else 32):
    b,e,k=(sig[i],sig[i+1],0) if group<2 else (0,0,i)
    m=e+k*h
    if 2*m>x or (group==0 and 400*m>111*x):break
    # Finite truncations may discard any suffix
    if m>max(80000,(y*12)//100+2*h) and group<2:break
    if group>=2 and i>1+y*.063/l+3.4*math.sqrt(.063*y/l):break
    s=q(m); sh=shift(s,a,u); R=res(s,a,u)
    if group==0:
     z=B(min(120,max(12,math.ceil(760*math.sqrt(float(R))/float(u)**.25))))/1000
     w=ceil6(sh+R/z)
     rows.append((l,h,x,y,b,e,-w,w,k))
    else: rows.append((l,h,x,y,b,e,-ceil6(sh+R*R/u),ceil6(sh),k))
 return rows
if sys.argv[2]=='plan':
 for row in plan(): print(*row)
 sys.exit()
grid={}
for line in open('results/gaps%d.txt'%ctx.prec):
 k,x,y,n,L=map(int,line.split())
 if n==1:grid.setdefault(k,[]).append((F(x,1000),F(y,1000)))
def bb(f):return B(f.numerator)/f.denominator
def gap(k,c,d):
 # cover [c,d] by exact rational left-anchored tiles. Propagate the shifted threshold.
 best=B(9)
 for l,h in grid.get(k,[]):
  if h<=c:continue
  if l>c:break
  j=min(d,h); e=1/bb(c)
  v=6*bb(c)-B(14)/5*bb(l)-(2*k+8)*bb(j-l)-5-B(3)/4*k*k*e-shift(B(k),B(1),bb(c))
  if not v>0:return None
  best=min(best,dn(v/bb(j))); c=j
  if c==d:return best
 return None
rows=plan()
assert [tuple(map(int,l.split())) for l in open('data/gain.rows')]==rows
tab={}
values=open('data/gain%d.txt'%ctx.prec).readlines()
assert len(values)==len(rows)
sample={}
ixs=open('results/check%d.ids'%ctx.prec).readlines()
other=open('results/check%d.txt'%ctx.prec).readlines()
assert len(ixs)==len(other)==16
for idx,(key,line) in enumerate(zip(ixs,other)):
 i,left,right=map(int,key.split())
 j,dval=line.split()[:2]
 assert int(j)==idx and (left,right)==tuple(edges[idx:idx+2])
 assert rows[i][0]<=left and right<=rows[i][1] and B(dval)>0
 sample[i]=dn(B(dval)-B('1e-8'))
for i,(row,line) in enumerate(zip(rows,values)):
 ix,v=line.split()[:2]; assert int(ix)==i
 # Printed down guard, then positive part
 D=max(B(0),dn(B(v)-B('1e-8')))
 if i in sample:D=min(D,sample[i])
 l,h,x,y,b,e,low,high,k=row
 tab.setdefault((l,x),[]).append((b,e,low,high,k,D))
def certify(l,h,x,y):
 g=max(a for a in groups if a<=l)
 if (g,x) not in tab:return B(0),0
 A=q(h);U=q(x);V=q(y);E=A/U
 R=tab[g,x]; parts=[]
 if l==0:
  for b,e,low,high,k,D in R:
   if not D>0:break
   assert 400*e<=111*x
   s=q(e); sh=shift(s,A,U); r=res(s,A,U)
   width=q(min(-low,high)); assert width>sh
   # Only project the intersection of the window with the spectrum.
   if not (3*A+3*s+3*s*s/(4*U)+width < 6*U):break
   parts.append((s,D,up(r/(width-sh)),r/U))
 else:
  for k in range(500):
   if k*h*2>x or (k>40 and k*h*400>111*x):break
   s=A*k; r=res(s,A,U); sh=shift(s,A,U)
   if not 3*A+3*s+3*s*s/(4*U)+sh <6*U:break
   G=gap(k,F(x,h),F(y,l))
   if G is None:break
   # A k-bin may touch more than one sigma slab.
   left=k*l; right=k*h; D=B(1000)
   for b,e,low,high,kk,v in R:
    if g>=13000 and kk!=k:continue
    if e+kk*h<left or b+kk*l>left:continue
    top=min(right,e+kk*h); w=q(top);rr=res(w,A,U);ss=shift(w,A,U)
    if not (q(-low)>ss+rr*rr/(G*U) and q(high)>ss):continue
    D=min(D,v);left=top
    if left==right:break
   if left<right or D==1000 or not D>0:break
   parts.append((s,D,up(r/(G*U)),r/U))
 if not parts:return B(0),0
 # Verify the transmission and current domain uniformly
 assert x*1000000>=48*h*h and x>=6*h
 best=B(0);used=0;z=B(0);D0=prev=parts[0][1];err=B(0)
 mu=up(Y*(2*V+A+3*A*A/(4*U)))
 if l:
  L=up(Y*(2*V/q(l)+1+3*A/(4*U)));pk=(-L).exp()
 for k,(s,v,ff,re) in enumerate(parts):
  assert (s+2*A)*A*A/U<B(12)/1000 and s+2*A<U
  D=min(prev,v)
  if l:
   z+=D*pk;pk=pk*L/(k+1);P=z
  else:
   if s>mu:
    ch=(-(s*(s/mu).log()-s+mu)/A).exp()
    stir=1/((2*B.pi()*s/A).sqrt()*(1-mu/s))
    p=dn(1-ch*min(B(1),up(stir)))
   else:p=B(0)
   if k:z+=(prev-D)*last
   P=z+D*p;last=p
  prev=D
  t=s/U; S=(1-t).sqrt()
  err=max(err,up(((B(1)/2+B('0.1183')*E)/4).sqrt()*D.sqrt()*
         (re+(4+B(5)/4*E+3*t+B(3)/4*t*t+shift(s,A,U)/U)*ff)))
  # Fixed point b of the Lipschitz Poisson parameter (extended constantly).
  gam=Y/(2*S); L0=Y*(2+E+3*E*E/4); rb=Y*(1+2*(1-S)+3*E/4)
  d1=gam*gam.exp()
  d2=2*((1+gam)**2*(L0**2+5*E*L0)+rb**2*(E*L0+4*E*E))/(1+S)**4
  # Penalize Rk/(2c) below one only in proportion to k/c.
  M=dn(P-D0*(d1+d2+L0/(2*(1+S))))
  if M>0 and M.sqrt()>err:
   ans=dn((M.sqrt()-err)**2)
   if ans>best:best=ans;used=k+1
 return best,used
for l,h in zip(edges,edges[1:]):
 total=B(0);count=0
 for x,y in zip(ug,ug[1:]):
  v,n=certify(l,h,x,y); total+=v*(q(y)**2-q(x)**2)/2
  count+=int(n>0)
  print('u',l,x,y,n,v.str(13))
 G=dn(total/(2*B.pi()**2))
 print('G',l,h,int((G*100000).lower().floor().unique_fmpz()),count,G.str(18),flush=True)
