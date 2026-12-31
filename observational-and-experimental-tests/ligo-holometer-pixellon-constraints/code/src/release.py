from pathlib import Path
import numpy as np,re
out=Path('data/s5.txt').open('w');print('# Hz ReOmega RePEM sigma ImOmega ImPEM',file=out)
def part(q):
 m=re.fullmatch(r'(.+?)([+-]\d+(?:\.\d+)?(?:e[+-]?\d+)?)i',q)
 assert m,q
 return m.groups()
for l in Path('data/Fig6Left_S5H1H2_highfreq_result.txt').read_text().splitlines()[1:]:
 f,y,e,s=l.split()
 if s=='Inf':assert y==e=='NaN';continue
 a,b=part(y);c,d=part(e)
 print(f,a,c,s,b,d,file=out)
out.close()
p=np.loadtxt('data/s5.txt')
print('S5 bands (lo,hi] with 460 Hz included',len(p))
for lo,hi in [(460,1000),*np.loadtxt('data/s5_table.txt')[:,:2]]:
 f,y,e,s,im,ip=p[((p[:,0]>lo)|(lo==460))&(p[:,0]<=hi)].T
 print(lo,hi,len(f),*[np.average(b,weights=1/s**2)*1e4 for b in (y,e)],1e4/(s**-2).sum()**.5)
for lo,hi,*target in np.loadtxt('data/s5_table.txt'):
 l=p[((p[:,0]>lo)|(lo==460))&(p[:,0]<=hi)]
 w=l[:,3]**-2
 vals=[np.average(l[:,j],weights=w)*1e4 for j in (1,2)]+[1e4/w.sum()**.5]
 assert all(round(x,1 if abs(t)>=10 else 2)==t for x,t in zip(vals,target))
print('All 15 stage IV tabulated entries match within printed rounding')
print('extra vector freqs',np.setdiff1d(np.loadtxt('data/s5_figure.txt')[:,0],p[:,0])[:20])
with open('data/PRL.txt','w') as out:
 print('# MHz cross_m2_per_Hz variance imag',file=out)
 for l in Path('data/holo_data_PRL2016.csv').read_text().splitlines():
  if l.startswith('#') or not l.strip():continue
  f,p,q,y,i,v=map(str.strip,l.split(','))
  if 1<=float(f)<=10:print(f,y,v,i,file=out)
print('PRL count',len(np.loadtxt('data/PRL.txt')))
