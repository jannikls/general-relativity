"""Check of the logz(low=True) expression in the supplied note."""
from flint import arb,ctx
import platform
print(platform.node())
for bits in (256,512):
 ctx.prec=bits
 for x in (100, 6*arb('3.6e8')*16*(1+arb(2).log()),6*arb('5.6e9')*16*(1+arb(2).log())):
  t=arb(x)
  z=2*(-t).exp()*t.bessel_i(1)/t
  q=(2/arb.pi()).sqrt()/t**arb('1.5')
  assert z<q*(1-3/(8*t))
  assert z>q*(1-3/(4*t))
  print(bits,'t',t.str(13),'Note B approximation minus integral',(q*(1-3/(8*t))-z).str(15),'PASS')
