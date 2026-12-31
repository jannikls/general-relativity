"""Independent triangular inversion for all projected source pairs up to a cutoff."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import sympy as S
from functools import lru_cache
x=S.Symbol('x')
D=x**2-1
p=lambda l:S.legendre(l,x)
@lru_cache(None)
def gaunt(i,j,k):
    poly=S.Poly(p(i)*p(j)*p(k),x)
    return sum(a*(2*k+1)/(n+1) for (n,),a in poly.terms() if n%2==0)
def invert(src,k,m):
    src=S.Poly(src,x)
    ans=S.S.Zero
    last=0
    assert (src.degree()+k+m)%2==1
    for j in range(src.degree(),-1,-2):
        diag=(j+m-k)*(j+m+k+1)
        assert diag!=0
        last=(src.nth(j)+(j+2)*(j+1)*last)/diag
        ans+=last*x**j
    e=D*ans.diff(x,2)+2*(m+1)*x*ans.diff(x)+(m*(m+1)-k*(k+1))*ans
    assert S.expand(e-src.as_expr())==0
    return ans
def run(N):
    tested=nonzero=forbidden=mono=0
    for i in range(1,N+1):
        for j in range(1,N+1):
            t=p(i).diff(x)*p(j).diff(x)
            for k in range(i+j+1):
                a=gaunt(i,j,k)
                if (i+j+k)%2:
                    assert not a
                    forbidden+=1
                    continue
                assert bool(a)==(abs(i-j)<=k)
                for m,source in enumerate([(D*t).diff(x),t]):
                    if m==1 and k==0: mono+=1
                    else: tested+=1
                    if a:
                        invert(a*source,k,m)
                        nonzero+=int(bool(k or not m))
    print('cutoff',N,'slots',tested,'nonzero',nonzero,'odd projections',forbidden,'extra normal monopole slots',mono)
    if N==5: assert tested==175
if __name__=='__main__':
    run(5)
    run(9)
