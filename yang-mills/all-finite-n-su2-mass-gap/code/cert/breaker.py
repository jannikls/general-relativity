"""Small independent challenges to the quartic and trace calculations."""
from pathlib import Path
from math import factorial,prod
from itertools import combinations_with_replacement as pairs,product
from fractions import Fraction as Q
import sympy as s
import radial,rational

ROOT=Path(__file__).resolve().parents[1]
def rank_check(n):
    # Extract the actual Cartesian coefficients, before taking any averages.
    m=s.zeros(n)
    v=[]
    for i,j in pairs(range(n),2):
        x=s.Symbol('m'+str(i)+str(j))
        m[i,j]=m[j,i]=x
        v.append(x)
    S=s.trace(m)
    y=s.symbols('y:'+str(n))
    quad=(s.Matrix(y).T*m*s.Matrix(y))[0]
    def lap(f):return sum(f.diff(t,2) for t in y)
    r=sum(t*t for t in y)
    f=s.expand(quad**2)
    h=s.expand(f-r*lap(f)/(2*(n+4))+r*r*lap(lap(f))/(8*(n+4)*(n+2)))
    assert s.expand(lap(h))==0
    cols=[S**2,s.trace(m*m)]
    for a in [S*m,m*m]:
        cols.extend((a-s.eye(n)*s.trace(a)/n)[i,j] for i,j in pairs(range(n),2))
    cols.extend(s.Poly(h,*y).coeffs())
    mons=[x*z for x,z in pairs(v,2)]
    M=s.Matrix([[s.Poly(c,*v).coeff_monomial(t) for t in mons] for c in cols])
    assert M.rank()==len(mons)==(6 if n==2 else 21)

def cartesian(n):
    # Evaluate Delta by univariate coefficient extraction at a fixed rectangular
    # matrix along every coordinate direction. An isotropic flavour argument
    # kills all auxiliary trace terms, even in a marked product.
    t=s.Symbol('t',real=True)
    X=s.Matrix(3,n,lambda i,j:((3*i+2*j+i*j+1)%7)-3)
    X[0,0]+=1
    xi=s.Matrix([1,s.I]+[0]*(n-2))
    assert (xi.T*xi)[0]==0
    def eval_m(X):
        M=X.T*X
        v=xi
        T=[0]
        for j in range(1,6):
            v=(M*v).applyfunc(s.expand)
            T.append(s.expand((xi.T*v)[0]))
        G=X*X.T;S=s.trace(G)
        return S,(S**2-s.trace(G*G))/2,G.det(),T
    S,U,D,T=eval_m(X)
    def value(key):
        i,j,k,a=key
        return S**i*U**j*D**k*prod(T[p] for p in a)
    dPower=int(n>2)
    tags=list(pairs(range(1,min(4,n)),2))
    lap={a:0 for a in tags}
    for i,j in product(range(3),range(n)):
        Y=X.copy();Y[i,j]+=t
        y,z,d,q=eval_m(Y)
        for a,b in tags:
            poly=s.Poly(y*z*d**dPower*q[a]*q[b],t)
            lap[a,b]+=2*poly.nth(2)
    for a in tags:
        key=1,1,dPower,a
        v=value(key)
        j=sum(s.Rational(c.numerator,c.denominator)*value(k) for k,c in rational.action(n,100,0,key).items())
        predicted=(s.Rational(3*n,2)+2*(3+3*dPower+sum(a))-S/4+U/(8*(n-1))-s.Rational(9*n,8))*v-lap[a]
        assert s.expand(j-predicted)==0
    # Independent Fischer pairing via coefficient arrays. Use a diagonal
    # Gram matrix of rank min(n,3) to keep polynomials small.
    x=s.symbols('x:'+str(n));r=sum(z*z for z in x)
    def lap_x(f):return sum(f.diff(z,2) for z in x)
    P=[sum(m**j for m in range(1,min(n,3)+1)) for j in range(15)]
    def mark(a):
        f=prod(sum(z*z*(i+1)**k for i,z in enumerate(x[:3])) for k in a)
        h=f-r*lap_x(f)/(2*(n+4))+r**2*lap_x(lap_x(f))/(8*(n+4)*(n+2))
        return s.Poly(h,*x).as_dict()
    pol={a:mark(a) for a in tags}
    for (i,j),(k,l) in pairs(tags,2):
        exact=sum(prod(map(factorial,e))*v*pol[k,l].get(e,0) for e,v in pol[i,j].items())
        def d(a,b):return [(P[a],b),(P[b],a),(4,a+b)]
        raw=4*(P[i+k]*P[j+l]+P[i+l]*P[j+k]+4*P[i+j+k+l])
        corr=sum(c*z*P[a+b] for c,a in d(i,j) for z,b in d(k,l))
        last=(P[i]*P[j]+2*P[i+j])*(P[k]*P[l]+2*P[k+l])
        assert (n+2)*(n+4)*(exact-raw)==-4*(n+2)*corr+8*last

def negative_checks():
    data=[list(map(int,l.split())) for l in (ROOT/'cert/trials').read_text().splitlines()]
    levels={(m,j):Q(u,10**6) for m,j,u in data[:205]}
    margins=[]
    for row in data[206:]:
        n,w,x,g,d,*_=row
        floors=radial.trace(n,w,levels,0)
        margins.append(((min(floors[:3])-Q(x+d,1000)),n))
        if n>2:
            old=3*radial.bracket(Q(n-1,32),3)[1]*levels[n+2,0]-Q(9*n,8)
            assert old<Q(x,1000)
        if n<=21:
            # Enumerate the relevant surrogate labels, including ties,
            # instead of using the closed-form trace minima.
            m=max(n,3);v=[levels[m,j] for j in range(4)]
            k=2 if n==2 else 3
            L=sorted(sum(p) for p in pairs(v,k))
            assert L[4]==min((k-1)*v[0]+v[3],(k-2)*v[0]+v[1]+v[2],3*v[1] if k==3 else 10**6)
            if n>2:
                A=[levels[n+4,j] for j in range(3)]
                L=sorted(a+b+c for a in A for b,c in pairs(v,2))
                assert L[3]==min(2*v[0]+A[2],v[0]+v[1]+A[1],2*v[1]+A[0],v[0]+v[2]+A[0])
    diff,n=min(margins)
    assert n==5 and Q(491,10**6)<diff<Q(492,10**6)
    assert diff-Q(1,1000)<0
    n,w,x,g,d,*_=data[209]
    assert n==5 and min(radial.trace(n,w,levels,1)[:3])<Q(x+d+1,1000)
    # The unshifted N=3 bound at the earlier width.
    L=radial.bracket(Q(1,16),3)[1]
    assert L*(2*levels[3,0]+levels[11,0])-Q(27,8)<Q(781,1000)
    assert radial.trace(3,70,levels,0)[0]>Q(1061,1000)
    # Replacing a low trial by the raised trial, relabelling j as j+1,
    # and duplicating a required direction must all fail independently.
    def rejects(f):
        try:f()
        except AssertionError:return
        raise AssertionError('mutation survived')
    rejects(lambda:radial.nodes(3,2339066,0))
    rejects(lambda:radial.nodes(3,2338066,1))
    row=data[207];n,w,x,g,d,q,a,b,*_=row
    name,A,count=next(rational.pencil(n,w,x,g,d,q,0,a,0))
    assert count==3 and name=='res'
    wit=(ROOT/'cert/witnesses').read_text().splitlines()
    V=[list(map(int,l.split())) for l in wit[9:12]]
    rational.negative(A,V)
    rejects(lambda:rational.negative(A,[V[0],V[0],V[2]]))
    weakened=next(rational.pencil(n,w,x,g,1,q,0,a,0))[1]
    rejects(lambda:rational.negative(weakened,V))
    print('Old odd floor insufficient in 58/58 rows. Minimum slack at N=5 in (491,492) millionths.')
    print('Node, multiplicity and residual challenges detected.')
if __name__=='__main__':
    for n in (2,3):rank_check(n)
    for n in range(2,7):cartesian(n)
    print('Quartic spans, directional Laplacians and direct Fischer coefficient checks passed.')
    negative_checks()
