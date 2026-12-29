"""An endpoint check for the sentence after Eq. (55) of arXiv:1501.07728.
All comparisons are rational. Run with assertions enabled. See README.md.
"""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Run without -O")
a,E,L = map(F,(".998",".792","1.74"))
w=1-E*E
A=a*a*w
def J(q): return L*L+A+q
def D(r): return r*r-2*r+a*a
def P(r): return E*(r*r+a*a)-a*L
def R(r,q): return P(r)**2-D(r)*(r*r+(L-a*E)**2+q)
def Rp(r,q): return 4*E*r*P(r)-2*(r-1)*(r*r+(L-a*E)**2+q)-2*r*D(r)
def K(r): return P(r)**2/D(r)-r*r-(L-a*E)**2

print("labels",a,E,L)
# At x with Rp(x,K(x))=0, Qs=K(x) gives an e=0 orbit.
u,v = map(F,("2.13170070198","2.13170070199"))
assert Rp(u,K(u))>0>Rp(v,K(v))
b,c = map(F,(".05974997",".05974999"))
assert D(v)>D(u)>0 and P(v)>P(u)>0
assert b<P(u)**2/D(v)-v*v-(L-a*E)**2
assert c>P(v)**2/D(u)-u*u-(L-a*E)**2
# -R''/2 at the double root
low=6*w*u*u-6*v+J(b)
high=6*w*v*v-6*u+J(c)
assert high>low>0
print("spherical r bounds",u,v,"Q bounds",b,c)
q=F(".01")
# R(0)<0, R(r+)>0, R(1.1)<0, R(x)>0 for Q<Qs and R(3)<0.
# At Qs, x is a double root. The inner two roots still exist.
assert 1-a*a>F(".063")**2 and 1-a*a<F(".064")**2
assert P(F("1.064"))<0<P(F("1.8")) and L>a*E
for k in q,c:
    assert R(0,k)<0 and R(F("1.1"),k)<0 and R(F("1.8"),k)<0 and R(3,k)<0
assert 0<q<b
# For all Q in [q,Qs), R(x,Q)=D(x)*(Qs-Q)>0.
# h=(J+d)/2, d=sqrt(J^2-4AQ). At Qs, U_theta^4 >= h*d.
d=F("3.44574")
assert d>0 and d*d<J(b)**2-4*A*c
assert high**2<F(".4909")**4*(J(b)+d)*d/2
print("Spherical limit    nu < 0.4909")

# At Q=.01 the four roots can each be bracketed by a sign change.
boxes=[("2.420357","2.420358"),("1.870281","1.870282"),
       ("1.069569","1.069570"),(".005519",".005520")]
bounds=[tuple(map(F,pair)) for pair in boxes]
for l,h in bounds: assert l<h and R(l,q)*R(h,q)<0
(l1,h1),(l2,h2),(l3,h3),(l4,h4)=bounds
assert l1>h2 and l2>h3 and l3>h4
# U_r^4 >= X*Y and U_theta^4 <= J^2.
X=w*(l1-h3)*(l2-h4)
Y=w*(l1-h4)*(l2-h3)
assert X*Y>F(".4912")**4*J(q)**2
print("Interior Q=0.01    nu > 0.4912")
