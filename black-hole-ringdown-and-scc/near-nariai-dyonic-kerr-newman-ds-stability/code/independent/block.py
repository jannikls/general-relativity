"""Outward enclosures on a 32 x 32 x 32 subdivision. No sample interpolation."""
from flint import ctx, arb
from itertools import product
import json
ctx.prec=128
ctx.threads=1
def boxes(l,r,n=32):
    return [arb(2*l*n+(2*i+1)*(r-l),r-l)/(200*n) for i in range(n)]
def run():
    limits=[[100000,0] for _ in range(3)]
    for x,c,a in product(boxes(21,22),boxes(101,103),boxes(20,21)):
        d=1+x+c
        h=1/(1+x+x*x+c*d+a*a)
        M=h*(1+x)*(1+c)*(x+c)/2
        Q=(h*x*c*d-a*a).sqrt()
        for b,v in zip(limits,[a/M,Q/M,3*h*M*M]):
            if not (v>0 and v<1):
                raise ArithmeticError('normalization')
            b[0]=min(b[0],int((v.lower()*100000).floor().unique_fmpz()))
            b[1]=max(b[1],int((v.upper()*100000).ceil().unique_fmpz()))
    return dict(zip(['spin','charge numerator','cosmological'],limits))
if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True, indent=2))
