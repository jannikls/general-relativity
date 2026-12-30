"""Attempts to falsify the endpoint argument and its extrapolation."""
from roots import *
from geometry import *
import sys,json
def obstruction():
    p=Q(0);Z=[]
    for v in reps:
        U0={(v,v):1}
        counts=[]
        for n in range(1,13):
            V=Counter()
            for (a,b),m in U0.items():
                for w in nb(b):
                    if w!=a:V[b,w]+=m
            U0=V
            if n%2==0:
                t=sum(m for (a,b),m in V.items() if b==v)
                counts.append(t)
                p+=Q(t,12*4*3**(n-1))
        Z.append(counts)
    b=Q(165,100)
    series,err=powers(2,b,55)
    u=series[1,0]/(2*(series[0,0]+err))
    # exp(-p log(3/2)) >= 1 - p/2
    assert 3*u*(1-p/2)>Q('1.08006') and p==Q(11822,177147)
    assert Counter(map(tuple,Z))=={(0,2,16,102,680,5034):8,(0,4,8,124,672,5292):4}
    print('12-position Jensen obstruction',Z[0],float(p),float(3*u*(1-p/2)),flush=True)
    return dict(p=str(p),counts=Z)
if __name__=="__main__":obstruction()
