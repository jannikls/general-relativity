"""Check displayed table values against sign brackets, solver logs and phase enclosures."""
import re,sys
from pathlib import Path
from decimal import Decimal as D,getcontext
if not __debug__:raise SystemExit('Python assertions required')
root=Path(__file__).resolve().parents[1]
src=Path(sys.argv[1]) if len(sys.argv)>1 else root
bundle=Path(sys.argv[2]) if len(sys.argv)>2 else root
sys.path.insert(0,str(bundle/'independent'))
from verify import rows,Ball,table,records
getcontext().prec=200
def tab(name,n=0):
 t=(src/(name+'.tex')).read_text().split(r'\begin{tabular}')[n+1].split(r'\end{tabular}')[0]
 return [[x.strip().strip('$') for x in l.rstrip('\\').split('&')] for l in t.splitlines() if l.startswith('$') and '&' in l][0 if name in ('charge','bach') else 1:]
def dec(x):return D(x.replace(r'\times10^{','e').replace('}',''))
tests=[]
def exact(a,b):
 assert a==b,(a,b)
 tests.append(a)
def rounded(x,b,extra=0):
 d=dec(x)
 diff=abs(d-b.m)+b.r+extra
 bound=D(5).scaleb(d.as_tuple().exponent-1)
 assert diff<=bound,(x,b.m,diff,bound)
 tests.append(d)
def pair(m,r,b):
 exact(dec(m),b.m)
 exact(dec(r),b.r)
def by(tag,k):
 return rows(records(tag+'-studio.log').splitlines(),k)
warm={n:(Ball(e),Ball(t)) for n,e,t,*args in by('warm','WARM')}
ratios={n:Ball(x) for n,x in by('warm','RATIO')}
cold={n:(Ball(e),Ball(t),Ball(d)) for m,n,e,t,_,__,d in table('roots') if m=='2.3'}
t=tab('thresholds')
exact([r[0] for r in t],[str(n) for n in [*range(5),*range(20,25)]])
for n,e,v,z in t:
 if int(n)<5:
  a,b=warm[n]
  rounded(e,a);rounded(v,b);rounded(z,ratios[n])
 else:
  a,b,d=cold[n]
  rounded(e,a,a.u*d.norm)
  rounded(v,b,b.u*d.norm*2)
ph={m:list(map(Ball,p)) for m,*p in table('phases')}
for m,*p in tab('thresholds',1):
 for v,b in zip(p,ph[m],strict=True):rounded(v,b)
fine={(m,n):(Ball(e),Ball(z),Ball(h)) for m,n,e,z,h,*q in rows(records('resolved-c.log').splitlines(),'DIRECT')}
for m,e,x,y in tab('thresholds',2):
 rounded(e,fine[m,'20'][0])
 for n,w in [('10',x),('20',y)]:
  _,z,h=fine[m,n]
  rounded('-'+w,z,h.u)
for power,count,a,b in tab('thresholds',3):
 j=re.fullmatch(r'10\^\{-(\d+)\}',power)[1]
 y=[D(x[1]) for x in table('anchors') if x[0]==j]
 exact(int(count),len(y));exact(D(a),min(y));exact(D(b),max(y))
vac={n:(Ball(f),Ball(s)) for n,f,s,h in table('vacuum')}
for j,a,f,s in tab('bach'):
 exact(D(a),-(D(j)+1)/200)
 for x,y in zip([f,s],vac[j],strict=True):pair(*x.split(r'\pm'),y)
pole=by('arc','POLE')[-1]
charge=[pole[j] for j in [0,1,3,4]]+by('arc','TIP')[-1]
for (_,m,r),ref in zip(tab('charge'),charge,strict=True):pair(m,r,Ball(ref))
schur={(n,m,side):Ball(v) for n,m,side,_,v in by('finite','SCHUR')}
for sizes,dim,a,b in tab('spectra'):
 n,m,q,eta=sizes.strip('()').split(',')
 exact(int(dim),8*int(m))
 for side,x in [('-1',a),('1',b)]:rounded(x,schur[n,m,side])
def printed(name,log):
 b=Ball(log)
 s=(src/(name+'.tex')).read_text().replace('\\ ','').replace(' ','').replace('\n','')
 m,r=log[1:-1].split(' +/- ')
 c,e=r.split('e')
 text=m+r'\pm'+c+r'\times10^{'+e+'}'
 assert text in s,(name,text)
 tests.extend([b.m,b.r])
printed('manuscript',by('replay','JOIN')[0][0])
printed('bach',by('arc','KERR')[0][0])
for t,k in [('replay','MODEL'),('radial','MIN')]:
 for v in by(t,k)[0][:2]:printed('spectra',v)
assert len(tests)>110
print('PASS',len(tests),'table and enclosure checks including warm and deep groups, six phases, signed shifts, anchors, vacuum, charge and Schur data')
