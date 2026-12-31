"""Supply exact ceiling decimal rationals. Even Lp integrals by LR, no quadrature."""
import sys,math,os
from pathlib import Path
from fractions import Fraction as Q
from functools import cache
from collections import defaultdict
from flint import arb,ctx,fmpq
from ratios import dim,reps,cls
from lr import tens
ctx.prec=int(os.getenv("BITS","256"))
def upper(x):
    # Ceiling to 24 exact decimal places after first significant digit
    x=arb(x).upper()
    if x==0:return "0"
    assert x>0
    k=max(0,26-math.floor(math.log10(float(x))))
    return str(int((x*10**k).upper().ceil().unique_fmpz()))+'e-'+str(k)
def walk():
    a={(0,0):1}
    for i in range(101):
        yield a
        z=defaultdict(int)
        for (p,q),m in a.items():
            for x,y in [(p+1,q),(p,q+1),(p-1,q+1),(p+1,q-1),(p-1,q),(p,q-1)]:
                if x>=0 and y>=0:z[x,y]+=m
        a=z
def data(b):
    B=arb(b); assert B>0 and B<6
    raw=defaultdict(arb);w=arb(1)
    for i,x in enumerate(walk()):
        for r,v in x.items():
            if sum(r)<=20:raw[r]+=w*v
        w*=B/(6*(i+1))
    e=2*w*6**101
    u={r:((x+e)/dim(r)/raw[0,0]).upper() for r,x in raw.items()}
    u[0,0]=arb(1)
    tail=(B.exp()/raw[0,0]-sum(x*dim(r) for r,x in raw.items())/(raw[0,0]+e)).upper()
    e3=(sum(B**i/math.factorial(i)*dim((i//2,i-i//2)) for i in range(21,101))+e*102**3)/raw[0,0]
    return u,tail,e3
def norm(u,e3,c):
    terms={r:v*dim(r) for r,v in u.items() if sum(r)<=10 and cls(3,r)==c}
    eps=e3+sum(v*dim(r)**3 for r,v in u.items() if sum(r)>10 and cls(3,r)==c)
    sq=defaultdict(arb)
    for r,x in terms.items():
        for s,y in terms.items():
            t=tens(r,s)
            for a,i in t.items():
                for b,j in t.items():sq[a,b]+=x*y*i*j
    return (sum(x*x for x in terms.values()).sqrt()+eps,sum(x*x for x in sq.values()).sqrt().sqrt()+eps)
def node(z):
    p=Path('nodes',z);p.mkdir(exist_ok=True)
    b=fmpq(int(z),1000)
    u,tail,e3=data(b)
    for P in [5,7,9]:
        L=reps(3,P)
        with open(p/f'r{P}','w') as f:
            print(3,P,3,file=f)
            for l in L:
                print(len(l),*['%d_%d'%r for r in l],file=f)
                print(*map(dim,l),file=f);print(*(upper(u[r]) for r in l),file=f)
            for c,l in enumerate(L):
                a=[r for r in u if cls(3,r)==c]
                y=sum(u[r]/dim(r) for r in a if r not in l)+tail/253**3
                I=sum(u[r]*dim(r)**3 for r in a)+e3
                print(upper(y),upper(I),file=f)
    with open(p/'n','w') as f:
        print(2,file=f)
        for i,v in enumerate(zip(*(norm(u,e3,c) for c in (0,1)))):print(2+2*i,*map(upper,v),file=f)
    with open(p/'crude.txt','w') as f:
        for c in [1,0]:
            a=[r for r in u if cls(3,r)==c and sum(r)]
            print(upper(max(u[r]**2 for r in a)+tail),upper(sum((dim(r)*u[r])**2 for r in a)+tail),file=f)
        print(1,1,file=f)
    print(z,upper(u[1,0]),upper(tail),flush=True)
def common():
    for n in (6,12):
        with open('nodes/s'+str(n),'w') as f:
            for l in open(f'exact/s{n}.rat'):
                s,x=l.rsplit(' ',1);print(s,upper(fmpq(x.strip())),file=f)
    for P in (5,7,9):
        L=reps(3,P);ix={r:(c,i) for c,l in enumerate(L) for i,r in enumerate(l)}
        out=[];hs=[]
        old=[]
        for r,(a,i) in ix.items():
            for s,(b,j) in ix.items():
                t=tens(r,s);assert min(t.values())>0 and sum(dim(k)*m for k,m in t.items())==dim(r)*dim(s)
                for k,m in t.items():
                    if k in ix:out.append((a,b,i,j,ix[k][1],m))
                old.append((a,b,i,j,upper(sum(fmpq(m,dim(k)) for k,m in t.items())),upper(sum(fmpq(m,dim(k)) for k,m in t.items() if k not in ix))))
                hs.append((a,b,i,j,upper(sum(fmpq(m,dim(k)) for k,m in t.items())) ,upper(max([fmpq(0)]+[fmpq(m,dim(k)) for k,m in t.items() if k not in ix]))))
        for prefix,values in [('max',hs),('lr',old)]:
            with open(f'nodes/{prefix}{P}','w') as f:
                print(*(ix[r[::-1]][1] for r in L[0]),file=f)
                for x in [out,values]:
                    print(len(x),file=f)
                    for a in x:print(*a,file=f)
if __name__=="__main__":
    for z in sys.argv[1:]:
        if z=='common':common()
        else:node(z)
