"""Independent exact check of the integrated lazy-walk series and its Bessel tail."""
from math import comb
from fractions import Fraction as F
from pathlib import Path


S=10**12
M=1024
def exp_bounds(x,k,degree=640):
    term=F(1)
    total=term
    for j in range(1,degree+1):
        term=term*x/j**k
        total+=term
    r=x/(degree+1)**k
    assert 0<r<F(1,2)
    return total,total+term*r/(1-r)
def convolution(a,b):
    # Binomial convolution of integer sequences, with no floating point or factorial division.
    out=[]
    for n in range(M):
        m=1
        s=0
        for i in range(n+1):
            s+=m*a[i]*b[n-i]
            m=m*(n-i)//(i+1)
        out.append(s)
    return out
def partial(q,c):
    a=[];b=[]
    for n,t in enumerate(c):
        def coeff(i):return comb(2*n,n+i)
        a.append(q*t+2*sum((q-i)*coeff(i) for i in range(1,q)))
        b.append(2*(t-coeff(q)))
    num=0
    for val in convolution(convolution(a,b),c):num=12*num+val
    return F(num,6*12**(M-1))
def main():
    assert __debug__
    lines=Path('records/cutoff.txt').read_text().splitlines()
    rows=[tuple(map(int,s.split()[1:])) for s in lines if s.startswith('capacity ')]
    assert [r[0] for r in rows]==[1,2,4,8,16,32]
    a,b=exp_bounds(F(M,6),1)
    u,v=exp_bounds(F(M,12)**2,2)
    c=[comb(2*n,n) for n in range(M)]
    caps={}
    strict={}
    for q,l,h,e in rows:
        part=partial(q,c)
        rl,rh=[F(2*q**4,3)*w**3 for w in (u/b,v/a)]
        assert l<S*part<l+1 and h-1<S*(part+rl)<=S*(part+rh)<h
        assert e-1<S*rl<=S*rh<e
        caps[q]=(F(l,S),F(h,S))
        strict[q]=part,part+rl,part+rh
    assert caps[1][0]<F(2,3)<caps[1][1]
    for q in (2,4,8,16):
        assert caps[q][0]*caps[2][0]>F(2,3)*caps[2*q][1]
    for s in lines:
        if s.startswith('separation '):
            q,margin=map(int,s.split()[1:])
            a=strict[q][0]*strict[2][0]
            lo=a-F(2,3)*strict[2*q][2]
            hi=a-F(2,3)*strict[2*q][1]
            assert margin<S*lo<=S*hi<margin+1
        if s.startswith('schedule '):
            B,t,k,q,err,ideal,budget=map(int,s.split()[1:])
            assert q==2**k and B*q<2*t*10000<=2*B*q
            assert err==S*(B*q-t*10000)//(20000*(q-1))
            assert 0<budget<ideal==t*{43000:148170335774,43535:35253100938}[B]//(6*q)
    print('Exact integer and rational replay OK for 6 capacities, 4 separations, 6 schedules')
if __name__=='__main__':main()
