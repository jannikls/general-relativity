"""Join the disjoint D shards for one precision. Run in package root on a numerical host."""
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
from pathlib import Path
import sys
p=sys.argv[1]
assert p in ('256','512')
hosts=['alpha','beta','gamma']
def rows(f):return Path(f).read_text().splitlines()
for tag,name in [('d','ltabrows'),('x','ltabrowsx')]:
 indices=[[],[],[]]
 table=rows('data/'+name+'.txt')
 out=[None]*len(table);omit=0
 for i,r in enumerate(table):
  if tag=='x' and int(r.split()[0])>=2000:
   out[i]=str(i)+' -9';omit+=1;continue
  j=i%10
  indices[0 if j<6 else 1 if j<8 else 2].append(i)
 for h,idx in zip(hosts,indices):
  raw=rows('logs/'+h+'/'+tag+p+'.txt')
  assert len(raw)==len(idx),(h,tag,len(raw),len(idx))
  for j,(s,i) in enumerate(zip(raw,idx)):
   me,d,cnt=s.split()
   assert int(me)==j and out[i] is None
   out[i]=str(i)+' '+d
 assert all(out)
 print(tag,p,len(out),'computed',sum(map(len,indices)),'thermal by design',omit,'thermal with sentinel',sum(float(s.split()[1])<=-9 for s in out))
 Path('data/'+tag+p+'.txt').write_text('\n'.join(out)+'\n')
