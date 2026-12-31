"""Recompute the weaker constants before the trial-function improvement."""
from fractions import Fraction as F
from math import comb
Y=F(17387,100000)
def coarse(cap):return F(4,5)-F(2,5)*cap+cap**2/25
assert coarse(F(1,4))==F(281,400)
assert coarse(Y)>F(7316,10000)
print('coarse',coarse(F(1,4)),coarse(Y),float(coarse(Y)))
K=F(2190891,10**6); B=F(19052,10000)
assert K*K>F(144,30) and B*B>F(28**2,6**3)
d=F(3371,10000)
p=[d,-K,F(11,3),-B*Y,-F(49,36)*Y*Y]
low=1
for i in range(128):
    # Taylor coefficients on the i-th box in the unit coordinate
    c=[sum(p[k]*comb(k,j)*F(i,128)**(k-j)/128**j for k in range(j,5)) for j in range(5)]
    for h in range(5):low=min(low,sum(c[j]*comb(h,j)/comb(4,j) for j in range(h+1)))
assert low>0
result=1-(F(1,2)+Y)*d+Y**2*d**2/4
assert result>F(7736,10000)
print('Earlier minimum Bernstein coefficient',low,'C >=',result,float(result))
# Uniform real bounds used in the complex analytic disk
p=F(1,20);w=F(1,25)
A=(1+p)**2/(1-w)**7-1-7*w
L=7*((1+p)**2/(1-w)**8-1)/8
assert A<8*w and L<1
assert (1+A)*18<24 and (1+w)**4*700<840
assert F(24**2*840**3+840**4//4+302**2*840**2,272**4)<100
print('fixed point sup',float(A/8),'Lipschitz',float(L))
