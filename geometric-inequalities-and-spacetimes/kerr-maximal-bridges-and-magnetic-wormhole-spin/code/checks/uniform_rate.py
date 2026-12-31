"""Rigorous interpolation bound, conditional only on the replayed row residuals.
Use coefficient l1 estimates on w and its first two t derivatives. No floats
enter inequalities. The segment ending at d=0 continues the last row flat.
"""
from fractions import Fraction as F
import csv
if not __debug__: raise RuntimeError('Assertions required')
class Jet:
    # bounds on |f|, |f'|, |f''|/2 w.r.t. segment parameter
    def __init__(self,a,b=0,c=0):self.v=(a,b,c)
    def __add__(self,z):
        if not isinstance(z,Jet):z=Jet(z)
        return Jet(*(a+b for a,b in zip(self.v,z.v)))
    __radd__=__add__
    def __mul__(self,z):
        if not isinstance(z,Jet):z=Jet(z)
        a,b,c=self.v
        d,e,f=z.v
        return Jet(a*d,b*d+a*e,c*d+b*e+a*f)
    __rmul__=__mul__
def deriv(a):
    # T_i' = i U_{i-1}
    return [(1 if j==0 else 2)*sum(i*a[i] for i in range(j+1,len(a),2)) for j in range(len(a))]
def norm(a):return sum(map(abs,a))
def bound(a,b):return Jet(max(norm(a),norm(b)),norm([i-j for i,j in zip(a,b)]))
with open('kerr/kerr_bridge_table.csv') as file:
    rows=[(1-F(row['a'])**2,[F(row['w_'+str(i)]) for i in range(41)]) for row in csv.DictReader(file)]
assert len(rows)==108 and rows[0][0]==1
rows.append((F(0),rows[-1][1]))
cmin=1
worst=gap=0
print("d_upper,d_lower,C_lower,residual_upper,scaled_gap_upper (display values)")
for (a,u),(b,v) in zip(rows,rows[1:]):
    assert a>b
    assert min(y[0]-norm(y[1:]) for y in (u,v))>0
    d=Jet(a,a-b)
    q=Jet(1-b,a-b)
    w=bound(u,v)
    p=bound(deriv(u),deriv(v))
    h=bound(deriv(deriv(u)),deriv(deriv(v)))
    H=4
    r=1+d*w
    S=r*r+q
    B=1+d*w*w
    c=1-a*(w.v[0]**2+4*p.v[0]**2)
    assert c>F(1,2)
    cmin=min(cmin,c)
    C=B+H*d*p*p
    # Plus denotes the bound for a signed sum or difference
    E=C*(S*(H*h+8*p+w)+r*B+q*p)+S*d*H*p*p*(w+4*p+H*h)
    # endpoint interpolation error <= sup |E''|/8. Final flat segment uses |E'|.
    err=F(1,10**30)+(E.v[2]/4 if b else E.v[1])
    worst=max(worst,err)
    local=8*F(22,7)*a*err**2/c**3
    print(*map(float,(a,b,c,err,local)),sep=',')
    gap=max(gap,local)
print('C lower bound',float(cmin),'max residual bound',float(worst),'max scaled variational gap',float(gap))
assert gap<F(9,10**6) and cmin>F(74,100) and worst<F(215,100000)
print('PASS')
