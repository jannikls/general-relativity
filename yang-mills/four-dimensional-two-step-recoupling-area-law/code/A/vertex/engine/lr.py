"""lr.py N P : tensor product table for the listed reps: 'c1 c2 r1 r2 s mult' (listed outputs) and h[r1][r2]=sum_{all S} mult/d_S"""
import sys
from collections import Counter
from fractions import Fraction
from ratios import reps,dim,cls
def weights(p,q):
    """weight multiplicities of (p,q) of SU(3) via Gelfand-Tsetlin; weights as (w1,w2) Dynkin"""
    a,b,c=p+q,q,0; W=Counter()
    for m12 in range(b,a+1):
        for m22 in range(c,b+1):
            for m11 in range(m22,m12+1):
                e1=m11; e2=m12+m22-m11; e3=a+b+c-m12-m22; W[(e1-e2,e2-e3)]+=1
    return W
def tens3(r,s):
    out=Counter()
    for (w1,w2),m in weights(*s).items():
        a,b=r[0]+w1+1,r[1]+w2+1; sg=1
        while True:
            if a==0 or b==0 or a+b==0: sg=0; break
            if a>0 and b>0: break
            if a<0: a,b,sg=-a,a+b,-sg
            elif b<0: a,b,sg=a+b,-b,-sg
        if sg: out[(a-1,b-1)]+=sg*m
    return {k:v for k,v in out.items() if v}
def tens(r,s):
    if len(r)==1: return {(k,):1 for k in range(abs(r[0]-s[0]),r[0]+s[0]+1,2)}
    return tens3(r,s)
