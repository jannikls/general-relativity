"""Recompute the four thermodynamic integrals, compare starts and quadratures."""
import csv,math
from pathlib import Path
from analyze import grids
from statistics import mean,stdev
from collections import Counter
def diag(write=False):
 a=list(csv.reader(open('data/scan.csv')))
 assert len(a)==10560
 assert Counter(' '.join(t[:9]) for t in a)==Counter(Path('data/scan.in').read_text().splitlines())
 assert len(set(t[8] for t in a))==len(a)
 dct={tuple(map(int,t[:6])):tuple(map(float,t[9:11])) for t in a}
 rows=list(csv.DictReader(open('data/scan.summary')))
 vals=[]
 for (g,d),panels in grids.items():
  def integrand(b,r,t0,L):
   if b==0:return 0.
   return (dct[g,d,L,L//2,b,r][t0]-dct[g,d,L,L,b,r][t0])*d*(d-1)*(L**d//2)
  def integral(limit,r,t0,L,coarse=False):
   acc=0.
   for lo,hi,n in panels:
    if lo>=limit:break
    h=(hi-lo)//n
    x=list(range(lo,min(hi,limit)+1,h))
    if coarse:x=x[::2]
    # composite Simpson, final trapezoid on a leftover coarse interval
    z=[integrand(b,r,t0,L) for b in x]
    v=sum(z[j]+4*z[j+1]+z[j+2] for j in range(0,len(z)-2,2))/3
    if len(z)%2==0:v+=(z[-1]+z[-2])/2
    acc+=v*(x[1]-x[0])/10000
   return acc
  sub=[r for r in rows if int(r['N'])==g and int(r['d'])==d]
  for row in sub:
   limit=round(10000*float(row['beta']))
   def calc(coarse=False):
    return [[integral(limit,r,i,2,coarse)-integral(limit,r,i,4,coarse) for r in range(8)] for i in [0,1]]
   x,y=calc();z=[(a+b)/2 for a,b in zip(x,y)]
   for j,v in enumerate(z):assert math.isclose(v,float(row['replicate'+str(j+1)]),abs_tol=1e-7)
   assert abs(stdev(z)/math.sqrt(8)-float(row['seDelta']))<1e-8
   assert abs(math.exp(mean(z))/float(row['purityRatio'])-1)<1e-8
   for L in [2,4]:
    D=mean(integral(limit,r,i,L) for r in range(8) for i in range(2))
    assert abs(D-float(row['D'+str(L//2)]))<1e-7
   vals.append([str(g),str(d),row['beta']]+[f'{s:.9g}' for s in (mean(z),mean(z[1::2]),mean(z[::2]),mean(x),mean(y),mean(sum(calc(True),[])),min(z),max(z))])
  q=vals[-len(sub):]
  print(g,d,'last',q[-1],'max coarse diff',max(abs(float(x[3])-float(x[8])) for x in q))
 if write:
  with open('data/diagnostics.csv','w') as f:
   w=csv.writer(f);w.writerow('N d beta delta hot cold early late coarse minRep maxRep'.split());w.writerows(vals)
 else:assert list(csv.reader(open('data/diagnostics.csv')))[1:]==vals
 return rows
def figure(rows):
 svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="660" viewBox="0 0 1040 660"><rect width="100%" height="100%" fill="#f8fafc"/><g font-family="Helvetica,Arial,sans-serif" fill="#132b42">']
 def label(x,y,t,size=14,anchor='start',weight=400):
  svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}">{t}</text>')
 label(36,41,'First doubling of full transfer purity',27,weight=700)
 label(36,69,'Log purity ratio D₁ − D₂. Positive values mean higher purity on the doubled box.',17)
 for j,((g,d),ticks) in enumerate(zip(grids,[[-4,0,4,8,12],[-10,0,10,20,30,40],[-3,0,3,6,9],[-40,-20,0,20,40]])):
  s=[r for r in rows if int(r['N'])==g and int(r['d'])==d]
  x=78+500*(j%2);y=135+260*(j//2)
  t=f'{d}D '+('U(1)' if g==1 else f'SU({g})')
  label(x,y-16,t,18,weight=700)
  a,b=float(s[0]['beta']),float(s[-1]['beta'])
  X=lambda u:x+410*(u-a)/(b-a)
  Y=lambda u:y+184*(ticks[-1]-u)/(ticks[-1]-ticks[0])
  for i in ticks:
   color='#405671' if not i else '#d3dce6'
   svg.append(f'<path d="M{x} {Y(i)} h410" stroke="{color}" stroke-width="{1.6 if not i else 1}"/>')
   label(x-10,Y(i)+5,str(i),14,'end')
  for i in range(5):
   u=a+i*(b-a)/4
   label(X(u),y+205,f'{u:g}',14,'middle')
  label(x+432,y+205,'β',16)
  def p(r,k=0):return '%.3f,%.3f'%(X(float(r['beta'])),Y(float(r['delta'])+k*float(r['seDelta'])))
  svg.append('<polygon fill="#a2dcd7" points="'+' '.join([p(r,2) for r in s]+[p(r,-2) for r in reversed(s)])+'"/>')
  svg.append('<polyline fill="none" stroke="#086a71" stroke-width="2.4" points="'+' '.join(map(p,s))+'"/>')
  for r in s:
   cx,cy=p(r).split(',');clr='#c54823' if float(r['delta'])<0 else '#086a71'
   svg.append(f'<circle cx="{cx}" cy="{cy}" r="3" fill="{clr}"/>')
 label(36,642,'Shading shows ±2 replicate SE. Scales differ. The 5D hot/cold split is large above β ≈ 1.63.',15)
 Path('data/steps.svg').write_text('\n'.join(svg+['</g></svg>\n']))
if __name__=='__main__':figure(diag(True))
