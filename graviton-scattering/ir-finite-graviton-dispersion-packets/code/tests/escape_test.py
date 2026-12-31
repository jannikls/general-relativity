"""Positive mixing for two independent widths at a point outside the capped problem."""
from independent import Q,I,m,log2,dec
from itertools import combinations
J=32768
B,X,D=20000,10000,1000
e=Q(1,16)
def arm(y,h):
    # At high spin the weights alternate. Bound between two successive partial sums.
    assert 400<J and h*h*J*(J+1)/y < 400**2
    coeff=Q(1)
    total=0
    for i in range(401):
        v=coeff*(m(i,h)-m(i+1,h)/(2*y))
        if i==400:return I(total,total+v)
        total+=v
        coeff*=Q(-(J-i)*(J+i+1),(i+1)**2)/y
def point(beta):
    y=Q(2*J,beta)**2
    n=J*(J+1)/y
    w=(B-D-X)/(2*(1+n))
    spin=X+n*w
    scalar=D+Q(B-D-X,2)
    assert spin+scalar+w==B and spin-w*n==X and min(w,spin,scalar-D)>0 and y>1
    def component(h):
        k=m(0,h)-m(0,h*e)-(m(1,h)-m(1,h*e))/2
        act=(spin+scalar)*k+w*y*y*(arm(y,h)-arm(y,e*h))
        return act-(4*log2+X*(m(3,h)-m(3,h*e))/2)
    return component(Q(1,2)),component(Q(1,4))
def det(a,b):return a[0]*b[1]-a[1]*b[0]
p={beta:point(beta) for beta in (4,20,60,90,120,160,200,260,350)}
for tri in combinations(p,3):
    a,b,c=map(p.get,tri)
    weights=[det(b,c),det(c,a),det(a,b)]
    if all(t.r<0 for t in weights):weights=[-t for t in weights]
    if min(t.l for t in weights)>0:
        print('uncapped J B X D',J,B,X,D,'widths 1/2 and 1/4, epsilon 1/16. Determinants strictly positive after common sign.')
        for beta,w in zip(tri,weights):
            frac=w/sum(weights)
            print('beta',beta,'residuals',*(dec(t.l) for t in p[beta]),'mix',dec(frac.l),'width<=',dec(frac.r-frac.l))
        print('PASS exact barycentric solution exists')
        break
else:raise AssertionError([(b,dec(f.l),dec(g.l)) for b,(f,g) in p.items()])
