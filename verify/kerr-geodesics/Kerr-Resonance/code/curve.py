"""Rational enclosures on a plotting mesh, after the common-bracket test."""
if not __debug__: raise RuntimeError("Run without -O")
from four_points import F,nu,left,right,R,boxes
for l,h in boxes:
    assert R(l,left)*R(l,right)>0 and R(h,left)*R(h,right)>0 and R(l,left)*R(h,left)<0
print("Q,lower_nu_1e12,upper_nu_1e12")
for i in range(10,341):
    q=F(i,2000)
    assert left<=q<=right
    l,h=nu(q)
    assert 0<=h-l<F("1e-10")
    print(q,l*10**12//1,-((-h*10**12)//1),sep=",")
