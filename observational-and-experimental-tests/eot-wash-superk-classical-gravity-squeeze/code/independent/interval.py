"""Independent Acb analytic integration, gamma-tail bracketing and inequality tests."""
import flint
from flint import acb, arb as R, ctx
from pathlib import Path
from decimal import Decimal
print('python-flint',flint.__version__)
def check(bits):
 ctx.prec=bits
 pi=R.pi();G=R('6.67430e-11');c=R(299792458);h=R('1.054571817e-34')
 def kernel(E,analytic):
  k=E/R('.51099895')
  w=1+2*k
  log=w.log(analytic=analytic)
  kn=2*pi*R('2.8179403e-13')**2*((k+1)/k**3*(2*k*(1+k)/w-log)+log/(2*k)-(1+3*k)/w**2)
  u=(E*R('1.8')/R('197.327'))**2
  return (1-R('3.343e23')*kn/R('.016'))*(1-u/8)**2*(-u/2).exp()/E
 J=R(0)
 for line in Path('.work/efficiency').read_text().splitlines():
  a,b,_,y=map(lambda x:int(Decimal(x)),line.split()[:4])
  if a<20:continue
  q=acb.integral(kernel,a,min(80,b))
  assert q.imag.contains(0)
  J+=q.real*64*(y-227)*4/(5*1814)
 flux=G*R('1.602176634e-19')**2/(12*pi**2*pi.sqrt()*R('8.8541878128e-12')*c**3)
 coeff=J*flux*R('22.5e9')*1497*86400*R('6.02214e23')/R('18.01528')
 print(bits,'Acb J',J.str(22),'Y',coeff.str(22))
 assert R('1.1193261333927745e-22')<coeff<R('1.1193261333927747e-22')
 DT=12*pi**2*R('1e-9')*(R(67900)/R('3.085677581491367e22')/(50*pi))**3
 assert DT<R('3.3e-67')
 K=3*h**2/(32*pi*pi.sqrt())*R('.75')*(4*pi*G)**2/(R('3.3e-67')*c**3)
 for n,lo,hi in [(376,'409.4956095852765','409.4956095852767'),(377,'410.5379522547890','410.5379522547893')]:
  assert R(lo).gamma_upper(n+1,1)>R('.05')>R(hi).gamma_upper(n+1,1)
  p=G*h/(4*pi.sqrt())*R('1.05')*R(lo).union(R(hi))/coeff
  white=(K/p).root(5)*10**6
  b=R('37.06').union(R('37.07'))/white
  print('N',n,'P',p.str(15),'white um',white.str(15),'ratio given bracket',b)
  assert R('7.515')<b<R('7.525')
  if n==377:
   assert R('4.92783832')<white<R('4.92783834')
   for tag,alt in [('no pad',white*R('1.05').root(5)),('Penrose factor',white*(8*pi).root(5)),('log prior swap',white*(R('3.3e-67')/(R('.32')*DT)).root(5)),('factor two missing',white/R(2).root(5)),('use 2pi twice',white*(2*pi)**R('.6'))]:
    assert not alt.overlaps(white)
    print(tag,alt.str(9),'REJECTED as baseline')
 r1=R('64.43219452519')*R('1e-9');r2=R('64.43219452520')*R('1e-9')
 heat=lambda r:R('1e-11')*r**5*(1+(R('1e14')*r/c)**2)
 assert heat(r1)<K<heat(r2)
 assert heat(R('6.5e-8'))>K
 print('heat root nm', (10**9*r1.union(r2)).str(15),'65 nm lower-cut mutation REJECTED')
for bits in [192,320]:check(bits)
