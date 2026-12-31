from pathlib import Path
import sys
def quart(hosts):
 t={}
 for h in hosts:
  for line in Path('logs/'+h+'.quart').read_text().splitlines():
   if line.startswith('precision '):
    _,p,_,b,*_=line.split()
    assert (h,p,b) not in t
    d={};t[h,p,b]=d
   if line.startswith('F '):
    _,i,j,m,e,z,_=line.split()
    assert int(m)>=int(z)>=int(e)>0 and (i,j) not in d
    d[i,j]=int(e),int(z)
 assert len(t)==len(hosts)*6 and all(len(v)==79 for v in t.values())
 for b in ('2370','2400','2430'):
  rows=[]
  for l in Path('data/'+b+'-rms.txt').read_text().splitlines():
   i,j,e=l.split()
   a,c=zip(*(t[h,p,b][i,j] for h in hosts for p in ('256','512')))
   assert max(a)==int(e) and max(c)-min(c)<=1
   rows.append(f'{i} {j} {max(c)}\n')
  yield Path('data/'+b+'-quart.txt'),''.join(rows)
if __name__=='__main__':
 for p,v in quart(sys.argv[1:]):p.write_text(v)
