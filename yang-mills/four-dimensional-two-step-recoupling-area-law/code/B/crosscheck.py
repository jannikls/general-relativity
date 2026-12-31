"""Independent floating point checks of the walk normalization and SU(3) Haar integrals.
Only the Arb route is used in the proof."""
import numpy as np
from pathlib import Path
import re,math

def numerical():
 s=Path('logs/nodeA.arb').read_text().split('precision 512')[0]
 def val(tag,part=s):
  return float(re.search('^'+re.escape(tag)+r' \[?([0-9.e\-]+)',part,re.M)[1])
 for g in (2,3):
  part=s.split('group '+str(g)+'\n')[1].split('group ')[0]
  t=val('t',part);k=val('k',part);F=val('F',part);M=val('moment',part)
  for L in (2,3,4):
   N=2*L
   # Count at the level of site determinants. The SU3 average over phases
   # retains only windings divisible by 32, negligible on these checks.
   modes=2*np.pi*np.arange(N)/N
   c=np.cos(modes)
   def f(alpha):
    return -np.log(1+5*t*t-2*t*(c[:,None,None]+c[None,:,None]+np.cos(modes+alpha/N))).sum()
   B=f(0)-f(np.pi) if g==2 else k/2*(f(0)-np.mean([f(a*np.pi/16) for a in range(32)]))
   q=(g-1)*B**N
   y=4*(g-1)*F**4/val('den',part) if L==2 else F**(L*L)*(g-1)/(2.01**L*M**(L-1)*g*g)
   ratio=q/(1-q)/y
   delta=abs(ratio/val(f'L {L} ratio',part)-1)
   print('colors',g,'L',L,'site determinant ratio',f'{ratio:.12g}','relative difference',f'{delta:.3g}')
   assert delta<1e-6
 # Weyl quadrature on a shifted grid, without using triangular integration.
 for n in (696,1392):
  z=np.exp(2j*np.pi*(np.arange(n)+.31)/n)
  a=z[:,None];b=z[None,:];c=(a*b).conjugate()
  t=(a+b+c)/3;w=abs((a-b)*(a-c)*(b-c))**2/6
  H=t.real;low=np.minimum(H,-H/2-abs(t.imag)*np.sqrt(3)/2)
  A=(np.exp(.507*H)-np.exp(.507*low))/.507
  for tag,h in [('min moment',low),('min squared',low**2),('A mean',A),('A square',A**2)]:
   x=np.mean(w*h);y=val(tag)
   print('Weyl mesh',n,tag,f'{x:.12g}','difference',f'{x-y:.3g}')
   assert abs(x-y)<1e-5
 print('passed numerical cross-checks')
if __name__=='__main__':numerical()
