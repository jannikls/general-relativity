"""Fresh .90 calibration with the same sector estimates at different parameters."""
import importlib.util
from fractions import Fraction as Q
from inputs import tails
from math import ceil
from panels import START
CHARGE=Q('4e-17')
def verify():
    spec=importlib.util.spec_from_file_location('reference_bounds',tails.__file__)
    t=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(t)
    t.FIRST=START[:15]
    t.d=t.Interval('.4358898943','.4358898944')
    t.A,t.D=t.Interval('.81'),t.Interval('.19')
    t.H,t.K,t.SCALE=Q('8.12'),Q('20.6'),Q('.946')
    p=t.Interval('3.1415926',Q(22,7))
    assert t.d.lo**2<Q('.19')<t.d.hi**2
    assert (2*p*(1/t.d-1)).lo>t.H and (2*p*(1/t.d+1)).lo>t.K
    assert (4*p/t.d).hi<29 and ((1-t.d)/(p*t.D)).hi<t.SCALE
    assert 2*(1+2*t.A.hi*Q('.51')**2+1/t.N**2)<3
    assert 2*(1+2*t.A.hi*Q('.18')**2+1/Q('3.5')**2)<3
    assert 1+t.A.hi*Q('.18')**2<Q('1.02')**2
    t.exterior()
    costs=[t.infrared(True),t.low(),t.high(),t.mid(),t.ultraviolet(True)]
    print('.90 reference omission costs in 1e-22 F',*[ceil(x*10**22) for x in costs])
    assert min(costs)>0 and sum(costs)<CHARGE
    return CHARGE
if __name__=='__main__':verify()
