"""Direct exact m=0 rational solutions. Unit rods, no fitted coefficients."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from seeds import *
from math import factorial
# psi=D F. Set t=1/u, s=-1/v, u=w(1+c)/2, v=w(1-c)/2.
def binom(x,n):return prod((x-i) for i in range(n))/Q(factorial(n))
def axis(name,c):
    h=list(map(abs,c))
    x=[h[0],-h[1],-h[2]]
    y=[-h[0],-h[1],h[2]]
    E=[one,one*0,-one];l=2;k=2*l+1
    L=difference(E,c,x,y,k,0)
    i0,j0=k-1-sum(x)//2,k-1-sum(y)//2
    base=[t**i*s**j for i in range(i0+1) for j in range(j0+1) if i+j<=i0+j0-l]
    cols=[L(p).to_dict() for p in base]
    R,r=fmpq_mat([[w.get(j,0) for w in cols] for j in sorted(set().union(*cols))]).rref()
    piv=[next(j for j in range(len(cols)) if R[i,j]) for i in range(r)]
    modes=[base[j]-sum(R[i,j]*base[v] for i,v in enumerate(piv)) for j in range(len(base)) if j not in piv]
    assert len(modes)==3 and all(not L(p) for p in modes),(name,len(modes))
    # Legendre projection in each order h=-2,-1,...,3. Parity separates tails.
    z=a
    def series(p):
        out=[one*0 for _ in range(6)]
        def coef(d,n,sg):
            return sum(binom(Q(d[0],2),j)*binom(Q(d[2],2),n-j)*sg**j*(-sg)**(n-j) for j in range(n+1))
        for (i,j,*rest),v in p.terms():
            for r in range(6):
                for w in range(6-r):
                    I,J=i0-i+r,j0-j+w
                    power=I+J-(k-1)
                    if power<=3:
                        out[power+2]+=v*(-1)**j*coef(x,r,-1)*coef(y,w,1)*((one+z)/2)**I*((one-z)/2)**J
        return out
    def project(p,i):
        poly=p*[1,z,(3*z*z-1)/2][i]
        return sum(c*Q(2*i+1,k+1) for (_,_,k,_,_),c in poly.terms() if k%2==0)
    S=list(map(series,modes))
    T=fmpq_mat([[project(p[2-j],j) for p in S] for j in range(3)])
    K=fmpq_mat([[project(p[3+j],j) for p in S] for j in range(3)])*T.inv()
    # Suppress the monopole response by adding the regular zero mode.
    reduced=K[1,1]-K[1,0]*K[0,1]/K[0,0]
    print(name,'raw Legendre map (tail rows, unit tide columns)',K,'rank',K.rank(),'monopole-suppressed dipole',reduced)
    assert reduced=={'ax':Q(-1,2),'K1':Q(2,3),'K2':Q(2,3)}.get(name,0)
    assert K.rank()==(2 if sum(h)==4 else 1)
    for i,p in enumerate(modes):print('N',i,p)
for name,c in signs.items():
    if name!='lapse':axis(name,c)
