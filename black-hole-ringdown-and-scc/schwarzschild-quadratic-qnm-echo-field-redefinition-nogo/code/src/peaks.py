"""Enclose only the local maxima of the nine-sample interpolants."""
from fractions import Fraction as Q
import numpy as np
from flint import arb as B, fmpq, ctx

def ball(x):
    return B(fmpq(x.numerator, x.denominator))

def evaluate(a, t):
    out=B(0)
    for c in reversed(a):
        out = out*t+c
    return out

def peak(w):
    # Square each exact binary pair before interpolation.
    j=int(np.abs(w).argmax())
    assert 4<=j<len(w)-4
    a=[Q(0)]*9
    for i in range(-4,5):
        z=complex(w[j+i])
        b=[Q(z.real)**2+Q(z.imag)**2]
        for k in range(-4,5):
            if k!=i:
                b=[(p-k*q)/(i-k) for p,q in zip([Q(0)]+b,b+[Q(0)])]
        a=[x+y for x,y in zip(a,b)]
    a=list(map(ball,a))
    d=[i*x for i,x in enumerate(a)][1:]
    dd=[i*x for i,x in enumerate(d)][1:]
    for k in (-1,0):
        assert evaluate(dd,B(k+.5,.5))<0
    lo,hi=Q(-1),Q(1)
    assert evaluate(d,ball(lo))>0 and evaluate(d,ball(hi))<0
    for _ in range(120):
        mid=(lo+hi)/2
        y=evaluate(d,ball(mid))
        if y>0:lo=mid
        elif y<0:hi=mid
        else: raise ArithmeticError('increase precision')
    t=ball((lo+hi)/2)+B(0,fmpq(1,2**120))
    return evaluate(a,t).sqrt()

def check(samples, start, power):
    for bits in (256,512):
        ctx.prec=bits
        p,h=map(peak,samples[:,start:])
        cn=B(360).sqrt()/12*15/(32*B.pi())*16/3/(B(35)/(2*B.pi())).sqrt()
        om=(B('.3736716844180418')**2+B('.0889623156889357')**2).sqrt()
        print('degree 18',int(power),bits,'nine-sample interpolant', (om*cn*h/(2*p*p)).str(18),flush=True)

if __name__=='__main__':
    from refine import run, write
    write(18,3.,'scratch/fine.txt',[10,20,40])
    run('scratch/fine.txt',1/32,check)
