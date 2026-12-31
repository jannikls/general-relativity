"""Small rational check of input inclusion, including the pi bracket used by roots.py."""
from pathlib import Path
t=p=Path(".")
from fractions import Fraction as Q
import re,json
def atan_inv(n):
    j=54
    s=sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(j))
    return s,s+Q(1,(2*j+1)*n**(2*j+1))
a,b=atan_inv(5)
c,d=atan_inv(239)
l,u=16*a-4*d,16*b-4*c
start=Q('3.14159265358979323846264338327950288419716939937510')
assert start<l<u<start+Q(1,10**50)
print('Machin alternating series encloses pi inside the 50-place interval')
pins=json.loads((t/'data/charts.json').read_text())
seeds=re.findall(r'"(-?\d+\.\d{64})"',(p/'data/centers.json').read_text())
source=(t/'src/verify.cpp').read_text()
chart=(t/'src/horizon.cpp').read_text()
up=(p/'data/shooting.txt').read_text()
delta=Q(1,2**185)+Q(1,2**250)
assert delta<Q(1,2**184)
for i in range(2):
    H,h,tau,T=seeds[6*i:6*i+4]
    assert [h,tau]==pins['h_t_at_18_over_13_centers'][i]
    assert all(chart.count(x)==1 for x in (h,tau))
    printed=pins['origin_phi_slope_35dp'][i]
    assert 'phi0 '+printed[0]+' phi1 '+printed[1] in up.split('S'+str(i+1)+'\n')[1].split('rc ')[0]
    for v,z in zip([H,T],printed):
        assert source.count(z)==1
        exact=[(Q(v)+sign*delta)/P**2 for P in (l,u) for sign in (-1,1)]
        margin=Q('5e-36')-max(abs(x-Q(z)) for x in exact)
        assert margin>0
        print('S'+str(i+1),z,'positive rounding slack',float(margin))
print('PASS all pins, full coordinate boxes, source strings and signed branch mapping')
