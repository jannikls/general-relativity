"""SU(2) x SU(2) weight characters. Hilbert series for n >= 4 external legs.
Use genuine integers, no sampling or modular reductions."""
from collections import Counter
from itertools import product,combinations
def letters(d,pol):
    p,q=(4+d,d) if pol==0 else (d,4+d)
    return product(range(-p,p+1,2),range(-q,q+1,2))
def hilbert(n,N):
    A={(0,0,0):Counter({(0,0):1})}
    for d in range(N+1):
        for pol in (0,1):
            for x,y in letters(d,pol):
                for i in range(1,n+1):
                    for j in range(pol,i+pol):
                        for k in range(d,N+1):
                            old=A.get((i-1,j-pol,k-d))
                            if old:
                                new=A.setdefault((i,j,k),Counter())
                                for (l,r),v in old.items():new[l+x,r+y]+=v
    for b in range(n//2+1):
        terms=[]
        for t in range(min(4,N)+1):
            ch=A.get((n,b,N-t),Counter()); val=0
            for sub in combinations(product((-1,1), repeat=2),t):
                i,j=[-sum(v) for v in zip(*sub)] if t else (0,0)
                val+=ch[i,j]-ch[i+2,j]-ch[i,j+2]+ch[i+2,j+2]
            terms.append((-1)**t*val)
        yield b,terms
if __name__=='__main__':
    for w in range(8,15,2):
        total=0
        for n in range(4,w//2+1):
            for b,terms in hilbert(n,w-2*n):
                a=n-b
                print(w,a,b,w-2*n,'Euler terms',terms,'dim',sum(terms))
                total+=sum(terms)*(1+(a!=b))
        print('total',w,total,flush=True)
