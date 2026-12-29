"""Refine the two positive-frequency modes at higher resolution."""
from refine import *
ctx.prec=260
def project(n,c):
    x=grid(188,c,True)[0]
    t=grid(n,c,True)[0]
    src=[arb(v.strip()) for v in open('fixed188_9.dat')]
    w=[]
    for i,a in enumerate(x):
        z=arb(1)
        for j,b in enumerate(x):
            if i!=j:z*=a-b
        w.append(1/z)
    r=[]
    for a in t:
        if any(a.overlaps(b) for b in x):
            r.append([int(a.overlaps(b)) for b in x])
        else:
            rat=[u/(a-b) for u,b in zip(w,x)]
            den=sum(rat)
            r.append([(v/den).mid() for v in rat])
    p=(arb_mat(r)*arb_mat(4,len(x),src[:-1]).transpose()).transpose().entries()+[src[-1]]
    with open(f'bg{n}_{c}.dat','w') as f:
        for v in p:print(v.str(65,radius=False),file=f)
if __name__=='__main__':
    n=224
    project(n,9)
    fixedbg(n,9)
    for l,num in [(2,0),(1,1)]:
        seed=complex(*map(float,open(f'mode{l}_188_9_{num}.dat').readline().split()))
        refine(n,9,l,seed,num)
