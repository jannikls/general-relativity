"""Both classes occur on the rational kappa=1 locus itself."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as Q
from family import exact
for n,p,a,b in [(2,Q(5),Q(2,3),Q(10,3)),(2,Q(49),Q(23,1120),Q(10643,10080))]:
    d=n*n
    q=(p+1)*(d-1)/(p+1-d)
    T=q*(1+a+b)
    M=(p+T)/2
    delta=d*(T-p)/(p+T)
    J2=p*q*d*(d-1)*(1+a)*(1+b)
    M2=M*(d-delta**2)
    k=-M*M2/J2
    print('n p q s1sq s5sq',n,p,q,a,b,'M J2 M2',M,J2,M2,'kappa',k,'sign and approx slack',exact(n,p,a,b))
    assert k==1 and J2<M*M*M*M
    if p==49:
        # (nc+s)^2 <= 2(d c^2+s^2). Hence even the lower south bound exceeds 1.
        upper=2*(d*(1+a)*(1+b)+a*b)
        assert upper<p+1 and exact(n,p,a,b)[0]==-1
        print('southern denominator squared <=',upper,'<',p+1)
    else: assert exact(n,p,a,b)[0]==1
print('PASS rational kappa=1 examples')
