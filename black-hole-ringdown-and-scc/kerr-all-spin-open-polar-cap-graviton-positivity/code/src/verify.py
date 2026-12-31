"""Audit serialized outputs in a fresh directory. Must run after report.py."""
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
from flint import arb as B,ctx
from pathlib import Path
import re
ctx.prec=512
def read(name):return Path(name).read_text().splitlines()
def table(name):return [tuple(map(int,s.split())) for s in read(name)]
rows=table('data/verified.txt')
assert rows==[tuple(map(int,g)) for g in re.findall(r'⟨(\d+), (\d+), (\d+), (\d+)⟩',Path('lean/Certificate.lean').read_text())]
original=table('data/final.txt')
assert len(rows)==len(original)==16
assert rows[0][0]==0 and rows[1][0]==2000 and rows[-1][1]==50000
assert all(l<h and g>=0 and d>=0 for l,h,g,d in rows)
assert all(x[1]==y[0] for x,y in zip(rows,rows[1:]))
for (l,h,g,d),(m,n,a,b) in zip(rows,original):
 assert (l,h)==(m,n) and g>=a and d<=b
 assert 909*(968*g-1000*d)>=(2255039928 if not l else 4626351864)
print('16 stronger pairs, Lean values and exact integer tests PASS')
for host in ('alpha','beta','gamma'):
 for p in (256,512):
  def log(tag):return read('logs/'+host+'/'+tag+str(p)+'.log')
  assert log('run')[-1]=='PASS '+str(p)
  assert log('exterior')[-1]=='PASS' and B(log('exterior')[-2].split(' ',2)[2])>B('.9879')
  assert '16 independent gain tiles positive' in log('cross')
  gain=log('gains');loss=log('loss')
  assert len(loss)==16 and len(gain)==560
  for i,(l,h,g,d) in enumerate(rows):
   total=B(0);prev=120000
   for s in gain[35*i:35*i+34]:
    tag,a,x,y,n,v=s.split(' ',5);assert tag=='u' and int(a)==l and int(x)==prev and int(y)>prev
    total+=B(v)*(int(y)**2-prev**2)/(2*10**12)
    prev=int(y)
   assert prev==2000000 and total/(2*B.pi()**2)>B(g)/100000
   key,a,b,floor,n,display=gain[35*i+34].split(' ',5)
   assert key=='G' and (int(a),int(b))==(l,h) and int(floor)>=g
   assert B(display)>B(int(floor))/100000
   key,a,b,ceiling,n,display=loss[i].split(' ',5)
   assert key=='L' and (int(a),int(b))==(l,h) and int(ceiling)<=d
   assert B(display.split(']')[0]+']')<B(d)/100000
  print(host,p,'34 x 16 gain intervals and 16 loss ceilings PASS')
# Strict analytic constants for the heat, vertical and integrated tail bounds
E=B(1).exp();pi=B.pi()
assert (2+8*B('-1.5').exp())/8<B('.4732')
x=B('63.84')
ratio=( (1-B('1.75')/x).sqrt()-B('.05')/x.sqrt())**2-B('15.70125')/x
assert ratio*x>B('6.6')**2 and ratio*B('.998')>B('.82')**2
assert 2*(B('26.4')/E).log()-(6*pi+1)/B('6.6')>B('1.5')
assert (6*pi+1)-2*B('.93')*14*(4*B('.93')*14/E).log() < -42
A=B(4000000);U=B(2000)
energy=U*40*A*U.sqrt()*(-A.sqrt()/2).exp()
dyadic=2*480*U**3*(-B(3).sqrt()*U**(B(3)/4)/2).exp()
other=50*(U+1/B('.75'))/B('.75')*(-B('.75')*U).exp()
assert energy+dyadic+other<B('1e-12')
print('heat, vertical and integrated tail constants PASS', (energy+dyadic+other).str(8))
