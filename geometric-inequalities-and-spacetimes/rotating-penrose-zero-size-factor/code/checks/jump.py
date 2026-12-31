if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
"""Remote-only alternative to complex integration. Use real power series and exact sphere moments."""
from math import comb,factorial
from flint import ctx,arb as B,fmpq as Q
import socket
ctx.threads=1
ctx.prec=256
print(socket.gethostname(),ctx.prec)
u=(1+B(10).sqrt())/3
f=(u**4/4-5*u**3/3+3*u**2)/25+1
assert f.contains(Q(109,100))
v=u*(u-2)*(u-3)/100
beta=(-1/(1-(4*u/11)**2)).exp()/50
assert 0<beta<Q(1,100) and v>0
# E[(1-mu^2)^k] with mu uniform on [0,1].
N=80
D=56
I=[Q(1)]
for n in range(1,N+D+2): I.append(I[-1]*Q(2*n,2*n+1))
def power(k):
    z=-2*k*beta
    # Degree D Taylor formula for exp at a nonpositive argument.
    e=abs(z)**(D+1)/factorial(D+1)
    return sum(I[k+i]*z**i/factorial(i) for i in range(D+1))+B(0,e.upper())
P=[B(1)]+[power(k) for k in range(1,N+1)]
# 1/(1+X) = 2/3 sum ((1-2X)/3)^n. Uniform error <= 3^(-N-1).
mean=sum(Q(2,3**(n+1))*sum(comb(n,k)*(-2)**k*P[k] for k in range(n+1)) for n in range(N+1))+B(0,Q(1,3**(N+1)))
tests=[('s-',4*u,'5.54970354689117'),('t',2*f.log(),'0.172355392482105'),
       ('Q-',16*B.pi()*v*v*mean,'0.00589998033456139'),('dm',f*v*v/2,'0.000102370007850856'),
       ('dX',I[1]-P[1],'0.00555301325512794')]
for name,a,s in tests:
    d=len(s.partition('.')[2])
    assert abs(a-Q(int(s.replace('.','')),10**d))<Q(1,2*10**d)
    print(name,a.str(27),'rounds to',s)
for i in [1,10,100,200,300,316,400,490,499,500]:
    j=Q(i,1000); m2=Q(1,4)+j*j
    # Square the desired horizon identity. Keep both sign checks.
    assert 1-2*m2>=0 and 4*(m2*m2-j*j)==(1-2*m2)**2 and j<=m2
    assert m2>(Q(1,2)+Q(622,1000)*j*j)**2 and m2>Q(1,4)+Q(6401,10000)*j*j
print('10 exact Kerr horizon and gap checks, including extreme PASS')
# Check conservative percentage quoted for the older .43 estimate.
r=Q(28655587,10**8)
for m2 in [(Q(1,2)+Q(43,100)*r*r)**2,r]:
    assert m2>Q(928882,10**6)**2*(Q(1,4)+r*r)
print('legacy .928882 split PASS')
