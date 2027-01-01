if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
import sys
import loc
from flint import arb,ctx
ctx.threads=1
d,al,m,s=sys.argv[1:5]
m=int(m)
R,out=loc.e1(d,al,m,s)
x=arb(s)-m*arb(al)
prediction=4*arb.pi()*arb(s)/(1-(-2*arb.pi()*x).exp())
def n(z):return z.str(16,radius=False)
row=[str(ctx.prec),d,al,str(m),s,n(prediction),str(R['dev'])]
for GD,GU,L in out:
    if L.contains(0):row+=['NA','NA']
    else:row+=[n((V/L-1)/arb(d)-prediction) for V in (GD,GU)]
print(' '.join(row))
