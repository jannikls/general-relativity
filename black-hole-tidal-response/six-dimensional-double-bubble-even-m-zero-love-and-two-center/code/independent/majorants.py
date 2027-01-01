"""Conservative analytic suprema for three.py. No floating point inputs."""
from fractions import Fraction as F
import json
from math import comb
if not __debug__:raise SystemExit(2)
for outer in (False,True):
    if outer:
        Z,Y,X,I,U,J,V,G,K,jac=F(1,4),1,F(11,10),F(6,5),F(5,4),F(4,3),F(11,10),3,3,1
    else:
        Z,Y,X,I,U,J,V,G,K,jac=4,2,6,3,6,3,6,100,10,6
    Z=F(Z)
    B=1+Y**2
    A=X**2+Z**2
    H=X**2+Z**2*Y**2
    for family in ['dist','alt']:
        P=X**2+Z**2
        L=V*(4*H+Z**2*(4*Y**2+2*B))
        for (i,j0,p0,l),v0 in json.load(open('boundary/data/c3_'+family+'.json')):
            j=2*j0
            for a in range(p0+1):
                k=a+l;b=p0+l-a;p=2*i+2+b+k
                factor=F(abs(int(v0))*comb(p0,a),2**40)*Z**(4+2*i)*U**b*I**p
                P+=factor*Y**j*V**k
                f=B*Y**j
                fy=B*j*Y**max(0,j-1)+2*Y**(j+1)
                fyy=B*j*max(0,j-1)*Y**max(0,j-2)+(4*j+2)*Y**j
                dx=b*(X+Z*Y/3)*J**2
                dy=b*(Z**2*Y+Z*X/3)*J**2
                u=p*(p+1)*A*I**2+2*p+b*(b+1)*H*J**2+2*p*A*dx*I
                l1=V**(k+1)*(u*f+B*fyy+(2*B*dy+2*Y)*fy)
                l2=k*V**max(0,k-1)*((k+1)*H*f+2*(A*(X+Z*Y/3)*(dx+p*I)*f+B*(Z**2*Y+Z*X/3)*(fy+dy*f)))
                L+=factor*(l1+l2)
        r=4*G*P+L
        bound=jac*B*max(P*r,r*r*K/4)*(1 if outer else 20**6)
        print(family,'outer' if outer else 'inner',float(bound))
        assert bound<(10**13 if outer else 10**49)
