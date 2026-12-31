from pathlib import Path
import sys
def parse(h,extra):
 a={}
 for l in Path('logs/'+h+('.extra' if extra else '.fourier')).read_text().splitlines():
  if l.startswith('precision '):
   _,prec,_,b,*_=l.split(); d={};a[b,prec]=d
  if l.startswith('F '):
   _,i,j,raw,rms,*_=l.split()
   assert (i,j) not in d and int(raw)>=int(rms)>0
   d[i,j]=int(rms)
 assert len(a)==(2 if extra else 4) and all(len(d)==79 for d in a.values()),[len(d) for d in a.values()]
 return a
def output(hosts,extra=False):
 a=[parse(h,extra) for h in hosts]
 for b in (['2430'] if extra else ['2370','2400']):
  rows=[]
  for i,j in a[0][b,'256']:
   vals=[m[b,p][i,j] for p in ['256','512'] for m in a]
   assert max(vals)-min(vals)<=1
   rows.append(f'{i} {j} {max(vals)}\n')
  yield Path('data/'+b+'-rms.txt'),''.join(rows)
if __name__=='__main__':
 for p,s in output(sys.argv[1:],Path('logs/nodeA.extra').exists()):p.write_text(s)
