"""Intersect the six rounded statements, using the weaker side of both inequalities.
No floating-point values enter either target test."""
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
import sys
from pathlib import Path
from fractions import Fraction as F
def get(host,p,tag):
 f='logs/'+host+'/'+tag+str(p)+'.log'
 lines=[s.split() for s in open(f) if s.startswith(tag[0].upper()+' ')]
 assert len(lines)==16
 return {(int(x),int(y)):int(n) for _,x,y,n,*_ in lines}
runs=[(t,p) for t in ['alpha','beta','gamma'] for p in (256,512)]
gg=[get(t,p,'gains') for t,p in runs];ll=[get(t,p,'loss') for t,p in runs]
orig=[list(map(int,l.split())) for l in open('data/final.txt')]
keys=[(l,h) for l,h,g,d in orig]
assert len(keys)==16 and keys[0][0]==0 and keys[1][0]==2000 and keys[-1][1]==50000
assert all(x<y for x,y in keys)
assert all(x[1]==y[0] for x,y in zip(keys,keys[1:]))
assert all(sorted(r)==keys for r in gg+ll)
fm=lambda x,n: str(x//10**n)+'.'+str(x%10**n).zfill(n)
rows=[];margins=[]
with open('data/verified.txt','w') as f,open('data/all.csv','w') as csv:
 print('l,h,'+','.join(h+'_'+str(p)+'_'+a for h,p in runs for a in ('gain','loss')),file=csv)
 for l,h,g0,d0 in orig:
  gain=[r[l,h] for r in gg];cost=[r[l,h] for r in ll]
  print(l,h,*(n for a in zip(gain,cost) for n in a),sep=',',file=csv)
  g=min(gain);d=max(cost);s=909*(968*g-1000*d)
  print(l,h,g,d,file=f)
  print(l,h,g,d,'N',fm(s,11),'range',max(gain)-g,d-min(cost))
  margins.append(s)
  rows.append('| '+ ' | '.join([fm(l,6),fm(h,6),fm(g,5),fm(d,5),fm(s,11),fm(909*(968*g0-1000*d0),11)])+' |')
assert min(margins)>=127*10**7 and min(margins[1:])>=357*10**7
print('uniform',fm(min(margins),11),'suffix',fm(min(margins[1:]),11))
Path('data/rows.md').write_text('\n'.join(rows)+'\n')
