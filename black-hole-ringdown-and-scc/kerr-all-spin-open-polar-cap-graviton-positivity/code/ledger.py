"""Exact decimal parser and independent rational accounting. Run on a numerical host."""
from fractions import Fraction as Q
import csv,re,sys
from pathlib import Path
from math import factorial
def require(test,context):
 if not test: raise ArithmeticError(context)
def series(k,n):
 return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))
piL=16*series(5,36)-4*series(239,13); piH=16*series(5,37)-4*series(239,12)
def bound(text):
 if text=='0':return Q(0),Q(0)
 match=re.fullmatch(r'\[([^ ]+) \+/- ([^ ]+)\]',text)
 if not match: raise ValueError(text)
 mid,rad=map(Q,match.groups())
 return mid-rad,mid+rad
def read(f):return Path(f).read_text().splitlines()
def pairs(path,p):
 raw=iter(read(path/f'gains{p}.log')); losses=iter(read(path/f'loss{p}.log'))
 for a,b,*_ in csvdata:
  x=120000; net=Q(0);used=0
  for k in range(34):
   tag,left,start,end,n,ball=next(raw).split(maxsplit=5);y=int(end)
   require(tag=='u' and int(left)==a and int(start)==x<y and int(n)>=0,(a,k))
   lo,hi=bound(ball);require(lo>=0 and (int(n)>0)==(lo>0),k)
   net+=(y-x)*(y+x)*lo;used+=int(lo>0);x=y
  tag,left,right,g,n,gb=next(raw).split(maxsplit=5)
  require(x==2000000 and tag=='G' and (int(left),int(right),int(n))==(a,b,used),a)
  require(net/(4*10**12*piH**2)>Q(int(g),10**5) and (bound(gb)[0]*10**5)//1==int(g),gb)
  key,left,right,d,n,lb=next(losses).split(maxsplit=5)
  v1,v2=lb.split('] ',1)
  require(key=='L' and (int(left),int(right))==(a,b) and int(n)>0,lb)
  require(int(d)-1<bound(v1+']')[1]*100000<int(d),lb)
  r,s=bound(v2);require(r<=151*Q(b,1000000)**3<=s,v2)
  yield int(g),int(d)
 require(not list(raw) and not list(losses),'trailing')
 require(read(path/f'run{p}.log')[-1]==f'PASS {p}',str(path))
 require(bound(read(path/f'exterior{p}.log')[-2].split(maxsplit=2)[2])[0]>Q('0.9879'),'gamma')
 print(path,p,'independent integration and loss rounding PASS')
def ints(name):return [tuple(map(int,s.split())) for s in read(name)]
records=list(csv.reader(read('data/all.csv')))
csvdata=[tuple(map(int,row)) for row in records[1:]]
require(len(csvdata)==16 and all(len(r)==14 for r in csvdata),'CSV shape')
runs=[(h,p) for h in ('alpha','beta','gamma') for p in (256,512)]
require(records[0]==['l','h']+[f'{h}_{p}_{t}' for h,p in runs for t in ('gain','loss')],'header')
file_lean=Path('lean/Certificate.lean').read_text().split('def rows')[1].split('def upperRows')[0]
lean=[tuple(map(int,x.split(','))) for x in re.findall('⟨([^⟩]+)⟩',file_lean)]
prior=ints('data/final.txt');require(len(prior)==16,'prior')
columns=[list(pairs(Path('logs')/h,p)) for h,p in runs]
if len(sys.argv)>1:
 for p in (256,512):require(list(pairs(Path(sys.argv[1]),p))==columns[0],'fresh run')
last=0;floors=[];best=[]
for i,(l,r,*row) in enumerate(csvdata):
 require(l==last<r and (i!=1 or l==2000),i);last=r
 col=[c[i] for c in columns]
 require(col==list(zip(row[::2],row[1::2])) and len(set(col))==1,i)
 gain=min(x for x,y in col);loss=max(y for x,y in col)
 a,b,g0,d0=prior[i];require((l,r)==(a,b) and g0<=gain and d0>=loss,i)
 price=Q(909,1000)*(Q(121,125)*Q(gain,100000)-Q(loss,100000))
 best.append((l,r,gain,loss));floors.append(price)
 print(l,r,gain,loss,'exact',price,'scaled integer',price*10**11)
require(last==50000 and best==lean==ints('data/verified.txt'),'join')
require(min(floors)==Q('0.02255039928') and min(floors[1:])==Q('0.04626351864'),'floor')
c0=sum(Q((-1)**i,4**(2*i)*factorial(2*i)) for i in range(8))
c1=c0+Q(1,4**16*factorial(16))
require(c0**3>Q('.909') and Q(401,400)**3<Q('1.005')**2,'factor')
require(min(floors)>Q('.0126')*Q('1.005') and Q('.0126')*8000>Q('.013296'),'low')
require(Q('1.562411')/8000>Q('.000013295') and Q(1980,9901)<Q(1,5)<Q(1580,6341),'middle')
require(Q('.013296')*Q(1,10)**3>Q('.000013295'),'upper')
print('sphere fraction',float(1-c1),float(1-c0),'both sharp floors, symmetry weight, seam comparisons PASS')
