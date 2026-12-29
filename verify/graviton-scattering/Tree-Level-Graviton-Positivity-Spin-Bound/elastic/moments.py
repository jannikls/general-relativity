"""Exact auxiliary calculations for the capped measures and continuum estimates."""
from math import comb, prod, ceil
from fractions import Fraction as Q
import re
from circuit import column
from planes import lean, rounded

def example(n,path,count):
    sites=[('B' if b=='true' else 'A',int(j),int(w)) for b,j,w in
           re.findall(r'⟨(true|false), (\d+), (\d+)⟩',path.read_text())]
    assert len(sites)==count and all(w>0 for _,_,w in sites)
    total=sum(w for _,_,w in sites)
    assert total==2*sum(w for c,_,w in sites if c=='B')
    assert all((c=='B' and j>=4) or (c=='A' and j%2==0) for c,j,_ in sites)
    def row(k):
        cols=[tuple(w*z for z in column(k,c,j)) for c,j,w in sites]
        return tuple(map(sum,zip(*cols,strict=True)))
    assert not any(v for k in range(2,n+1) for v in row(k))
    q=Q(3*row(1)[0],4*total)
    assert q>0
    print('degree',n,'sites',count,'largest spin', max(j for _,j,_ in sites),'exchange',rounded(q,9))
    if n==32:assert rounded(q,6)=='0.272713' and max(j for _,j,_ in sites)==65536

def costs():
    units=0
    for ch in 'AB':
        for j in (range(0,36,2) if ch=='A' else range(4,36)):
            L=j*(j+1)
            r=(2*j+1)*(2 if ch=='A' else 1)
            d=L**2 if ch=='A' else (L-20)*(L-28)
            b=1296*column(2,ch,j)[0]+200*min(0,column(10,ch,j)[0])
            assert d>=0
            area=Q(3*d-2*b,12) if b<=d else Q(d**3,12*b*b)
            units+=ceil(10000*r*area)
    assert units<=62130000
    C=132648810372
    assert 5**5*C**2<(28*5023)**5
    assert Q(243,1000)**5*34*35>1 and Q(240,1000)**5*35*36>1
    assert 25115*Q(483,1000)<12184 and 6213+12184==18397
    print('PASS 50 wave integrals, rounded sum in units of 1/10000 =',units)

def threshold(k):
    def d(J,i):return comb(J-4,i)*comb(J+4+i,i)
    H=(k+7)*(k+8)+(k+4)*(k+5)
    U=max(d(J,k+3)+(k+4)*(d(J,k)-d(J,k+4)) for J in range(k+4,H) if J*(J+1)<H)
    G=prod(Q((k+6)*(k+7)-(i+4)*(i+5)+(k+2)*(k+3),(i+1)**2) for i in range(2,k+1))
    print('k',k,'G',G,'U',U)
    return G,U

if __name__=='__main__':
    example(22,lean/'Joint/Example.lean',43)
    example(32,lean/'Example32.lean',63)
    costs()
    assert threshold(2)==(Q(50,9),14868)
    assert threshold(14)==(Q(4102553681163452300,10320453),65148787798632900)
