import re,sys
from pathlib import Path
from flint import ctx,arb as A
ctx.threads=1
for ctx.prec in (256,512):
 p=A.pi()
 n=A('162e12');k=A('2.43e12')
 lb=((n+1).lgamma()-(n-k+1).lgamma()-(k+1).lgamma())/A(2).log()
 print(ctx.prec,'lgamma',lb)
 assert lb>A('18202435036051')
 for j in range(11):
  t=A(j)/10; z=(1-t.acos()/p)/2
  w=1-(2*t.acos()/p)**2
  assert (2*(z**2-z+A(1)/6)+A(1)/24+w/8).contains(0)
 for b in (-4,0,2,4):
  # fixed-temperature and horizon response
  dr=-8-A(4)*b/3; dS=2*dr+A(8)*b/3
  F2=-2+A(3)*b/2
  assert (dS+16).contains(0) and -4*F2==8-6*b
  print('beta',b,'deltaC',-4*F2)
 assert A('25.402919')/4<A('6.350730')
 assert (3*A('1.702357')-A('5.107071')).contains(0)
 q=A('5280126243985.90885887');P=A('1.22089e19');g=A('.1712825632731505217')
 r=(p/g).sqrt()*q/P;D=36*q/13
 area=4*p*r**2;T=-D/(16*(p*r)**2);G=1/P**2
 for S in (A(0),2*p*area*T,4*p*area*T):
  v=-8*p*G*T+4*G*S/area;print('thetaPrime',v.str(14))
 assert (p/2*(-D/(16*(p*r)**2))+D/(32*p*r**2)).contains(0)
 assert (P**2*G-1).contains(0)
 assert 5282642885771//6*6==5282642885766
