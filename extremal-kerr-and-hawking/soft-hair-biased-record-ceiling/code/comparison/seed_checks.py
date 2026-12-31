"""Extra checks of the historical proof. Independent of the new record."""
import sys,json
from flint import arb as R,ctx
if not __debug__: raise RuntimeError('assertions disabled')
ctx.prec=256;ctx.threads=1
P=json.load(open('seed.json'))
pi=R.pi();a=R(P['a']);sg=R(P['sg']);m0=R(P['m0']);Smax=m0*R(P['sinf'])
# The lower odd Taylor partial sum of 2 J1(q)/q through i=11.
for i in range(32768):
    q=(R(i)/32768).union(R(i+1)/32768)*R('3.83')
    v=R(1)
    for n in range(11,0,-1):v=1-(q*q/4)*v/(n*(n+1))
    assert v>0
print('J1 positive through 3.83 by 32768 boxes')
K0=sum(R(e)*R(r)**2*pi/6 for e,r in P['wend'])
wmin=1/(2*Smax*(1+(pi*R('1e-9')/(2*m0.sqrt()))**2))
assert K0<wmin
print('unboxed origin Khat/w upper',(K0/wmin).str(14))
# Gaussian with matching second moment upper bounds mutual information
# for a uniform point, while conditioning on an independent Gaussian gives
# h(X+Z) >= h(X). Compare to the historical recorded interval.
lo=(a**2/(2*pi*R(1).exp()*sg**2)).log()
hi=(1+a**2/(12*sg**2)).log()
half=(1+a**2/(24*sg**2)).log()
loc=R('1.1711129','0.0000000136')
assert lo<loc and loc<hi and half<loc
for t,n in [(lo,'uniform lower'),(loc,'historical'),(hi,'variance upper'),(half,'half-variance')]:print(n,t.str(14))
print('clock coefficient at 3.768230',(1/R('3.768230')**3).str(18))
print('shifted grid ratio',(R('3.768230')/R('1.53795')).str(18))
print('shifted grid H0',(R('3.768230')*(R('1.02')**2*10**90/(R('.98')*16)).root(3)).str(18))
print('gain over repaired angular estimate',(R('4.65461')/R('3.479151')).__pow__(3).str(16))
print('gain of seed over repaired',(R('4.65461')/R('3.768230')).__pow__(3).str(16))
print('PASS')
