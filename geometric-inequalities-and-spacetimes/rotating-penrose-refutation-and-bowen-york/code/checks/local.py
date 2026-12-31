"""Alternative analytic disk and rational interval interpolation, from logs/finite.log."""
from compare import Q,fresh
from sympy import Matrix
from decimal import Decimal as D, localcontext, ROUND_CEILING, ROUND_FLOOR
def pr(a,up):
    with localcontext() as c:
        c.prec=28; c.rounding=ROUND_CEILING if up else ROUND_FLOOR
        return str(D(a.numerator)/D(a.denominator))
def interval(s,a,b):print(s,pr(a,False),pr(b,True))
j=Q('286.51970'); h=Q('0.0005')
r=Q('.08');w=Q('.06')
P=(1+r)**2/(1-w)**7-1-7*w;L=7*((1+r)**2/(1-w)**8-1)/8
assert P/8<w and L<1 and 22<r*j and 264<j-22 and j+22<309
d=fresh()
assert d['j286.51970']['M'][1]<18 and d['j286.51970']['R2'][1]<700
assert 18+17*P<26 and 700*(1+w)**4<890
assert 26**2*890**3+890**4//4+309**2*890**2<150*264**4
print('radius 22, P/8, L, C bound',float(P/8),float(L),150)
q=h/22
t=[-1,Q(-1,2),0,Q(1,2),1]
names=['286.5192','286.51945','286.51970','286.51995','286.5202']
inv=Matrix([[x**i for i in range(5)] for x in t]).inv()
def check(perturb=False):
    mid=[];rad=[]
    for i,n in enumerate(names):
        a,b=d['j'+n]['C']
        mid.append((a+b)/2+(Q('1e-16') if perturb and i==2 else 0))
        rad.append((b-a)/2)
    B=[];E=[]
    for i in range(5):
        row=list(map(Q,inv[i,:]))
        B.append(sum(a*b for a,b in zip(row,mid)))
        # The fifth-order term is common to all samples. Apply the linear form once.
        e=sum(abs(a)*b for a,b in zip(row,rad))+150*q**5*abs(sum(a*x**5 for a,x in zip(row,t)))
        e+=150*q**6*sum(abs(a)*x**6 for a,x in zip(row,t))/(1-q)
        E.append(e)
        if not perturb:interval('b'+str(i),B[i]-e,B[i]+e)
    def norm(i):return abs(B[i])+E[i]
    # Bound series after degree four via geometric ratios for second derivatives
    err=2*E[2]+6*norm(3)+12*norm(4)+150*20*q**5/(1-2*q)
    k,K=2*B[2]-err,2*B[2]+err
    if not k>norm(1):raise ValueError('curvature/end slopes')
    interval('curvature',k/h**2,K/h**2)
    # Mean value theorem, then quadratic bounds at the optimum.
    lo,hi=B[1]-E[1],B[1]+E[1]
    assert lo>0
    jlo,jhi=j-h*hi/k,j-h*lo/K
    A,Z=B[0]-E[0]-hi**2/(2*k),B[0]+E[0]-lo**2/(2*K)
    interval('stationary j',jlo,jhi);interval('local minimum C',A,Z)
    assert Q('286.51969')-Q('4.31e-6')<jlo<jhi<Q('286.51969')+Q('4.31e-6')
    center=Q('.83892774527081091657')
    assert center-Q('2.49e-21')<A<Z<center+Q('2.49e-21')
    assert Q('286.5196936426') < jlo < jhi < Q('286.5196936578')
    assert Q('.83892774527081091656835') < A < Z < Q('.83892774527081091656838')
    assert Q('1.49886e-10') < k/h**2 < K/h**2 < Q('1.50096e-10')
    print('Both local enclosures and rounding to 20 decimal places PASS')
check()
try:check(True)
except ValueError as e: print('REJECT center C + 1e-16:',e)
else:raise AssertionError
