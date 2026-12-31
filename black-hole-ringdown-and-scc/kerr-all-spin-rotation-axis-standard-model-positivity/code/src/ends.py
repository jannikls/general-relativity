"""Directed scalar checks for all three infinite remainders for matter."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from flint import arb as A,ctx
import os
ctx.prec=int(os.environ['BITS'])
assert ctx.prec in (256,512)
pi=A.pi()
a=A(13)/25;d=A(854)/1000;r=A(148)/1000;z=A(200);b=9*z/10
assert (1-a*a).sqrt()>d>A(85)/100 and 2*(1-d)/d<A(35)/100
assert A(12)/37<A(325)/1000 and a/2<A(261)/1000
assert 4*A('.01')**2*(A('.44')+A('.325')*A('.410'))<A('.001')
assert (A('1.27')).exp()*2*pi*A('.045')>1 and A('.27')*A('1.27').exp()<1
assert (2*30/(1+d)+A('.325'))/d<40
assert pi*(2-A('.325')/d)>4 and 1/(pi*(1-A(-8).exp()))<1
assert 64000*(d/2).sqrt()>z*z and 1/(8*d)<r and (15+a*a)/2<8
assert 1-2/z**2-2*a*r/z-8*r*r>A('.81')
fac=(2*b+1)/((2*b-1)*pi*(1-1/b**2).sqrt())
assert fac<1
slope=(6*pi+1)*r+A('1.8')*(A(1).exp()*r/A('3.6')).log()
assert slope<A('-.9')
assert 4*A(-32).exp()<1 and A(2).sqrt()>A('1.4')
assert (2*A(30).sqrt()+(4*30+1)/A(64000))*A(1).exp()/4<10
energy=2*10*64000*(A(-180).exp()+A(-320).exp())
assert energy<A('1e-25')
assert 2+a+2<5 and 1-A(5)/6400>A('.99')**2
assert (6*pi+1)/160+A('1.98')*(A(1).exp()/(160*4*A('.99'))).log() < -1
assert a*A(1).exp()/4*(2+(2*a+1)/6400)<1
ir=2*6400*A(-80).exp()
assert ir<A('1e-22')
assert 1-A('.325')/(30*d)>A('.97') and (2/(1+d)+A('.325')/30)/d<A('1.30')
assert 2*30<A(30*(2*pi*A('.97')-5)).exp()
assert A('1.30')/32<A('.055') and 8*d/a**2>25
assert 64000<72*30**2 and 32**3<72**2*30
assert (2+4/A(32)+1/A(64000))*A(1).exp()/4<2
assert 32*A('.2')>5 and 25*A('.9')>5
tail=432*30**3*A(-150).exp()/A('4.9')
assert tail<A('1e-24')
print('matter',ctx.prec,'adverse vertical slope',slope.str(16),'energy',energy.str(16),'IR',ir.str(16),'u tail',tail.str(16))
print('ENDPOINTS_OK')
