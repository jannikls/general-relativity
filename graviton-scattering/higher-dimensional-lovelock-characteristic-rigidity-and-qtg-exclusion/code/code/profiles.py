"""Diagonal wave formula, exact basis test and signed witnesses."""
from exact import *
for D in (5,6,7):
    d=D-2
    S=Slice(D,unit(D,0))
    def test(m):
        assert len(m)==d and sum(m)==0
        W=wave(D,D-1,{(i,i):x for i,x in enumerate(m)})
        B=linear(S.h(W),Z(D))
        def C(i,j):
            if i==j:return 0
            if j<i:return C(j,i)
            return 96*d*((m[i-1]+m[j-1]) if j<=d else -(d-2)*m[i-1])
        def predicted_entry(a,b):
            i,j=S.pairs[a];p,q=S.pairs[b]
            if i==j and p==q:return C(i,p)
            return -2*C(i,j) if a==b else 0
        assert B==mat(S.n,predicted_entry)
        M=mat(d,lambda i,j:C(i+1,j+1))
        value=det(M)
        assert 4*value==(-192*d)**d*prod(m)*(d-2)**2
        return value,prod(-2*C(i,j) for i,j in S.pairs if i!=j)
    for i in range(d-1):
        test([int(i==j)-int(j==d-1) for j in range(d)])
    m=list(range(1,d))+[-d*(d-1)//2]
    value,off=test(m)
    assert value*off!=0
    print('D',D,'basis',d-1,'profile',m,'minor',value,'off product',off)
print('PASS diagonal formulas')
