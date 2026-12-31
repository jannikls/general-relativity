if not __debug__:raise SystemExit('assertions needed')
from pathlib import Path
import sys,re,hashlib
from decimal import Decimal as D,getcontext
getcontext().prec=100
tag,b=sys.argv[1:]
lines=Path('result').read_text().splitlines()
print(lines[0],lines[-1],hashlib.sha256(Path('result').read_bytes()).hexdigest(),flush=True)
rows=Path('data/'+tag+'.txt').read_text().splitlines()
assert lines[-1]=='FAILED_ROWS 0'
A=[[D(0)]*192 for _ in range(8)]
done=set();bands={}
for l in lines[1:-1]:
 h,o=l.split(' : ')
 p,bit,i,*args=h.split(); i=int(i)
 assert bit==b and 0<=i<len(rows) and i not in done and rows[i].split()==args
 done.add(i)
 m,L,lo,hi,_,_,_,_,z0,z1,_=map(int,args)
 assert m==L and z0==(3740000 if tag=='gain' else 4000000) and z1==4280000
 bands.setdefault(m,[]).append((lo,hi))
 nums=re.findall(r'\[[^]]+\]|\S+',o)[5:]
 assert len(nums)==8*193
 for j in range(8):
  for k in range(192):
   mid,_,rad=nums[193*j+1+k].strip('[]').partition(' +/- ')
   v=D(mid)-D(rad or 0)
   assert v>=0
   A[j][k]+=v
assert len(done)==len(rows)
assert sorted(bands)==list(range(2,61 if tag=='gain' else 121))
for m,B in bands.items():
 end=-10000
 for l,r in sorted(B):assert end<=l<r;end=r
for j,R in enumerate(A):
 minimum=min(R)
 print('panel',tag,b,j,R.index(minimum),minimum)
 floor=([1244,1350,1459,1572,1686,1802,1921,2043] if tag=='gain' else [2150,2150,2241,2241,2335,2335,2431,2431])[j]
 assert minimum*1000>=floor
