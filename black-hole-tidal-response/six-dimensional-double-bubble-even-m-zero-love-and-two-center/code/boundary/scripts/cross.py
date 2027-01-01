if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from odd import *
l=Q(5489709681,10**10)
h=Q(5489709685,10**10)
u,_,_=calc(l,8)
v,_,_=calc(h,8)
assert u>0 and v<0
r=(l+h)/2
_,_,coeff=calc(r,3)
# |dq/dr| < 2; enclosing the entire crossing bracket with a fixed trial
_,cross,_=calc(r,3,coeff,h-l)
assert cross>Q(5,1000) and cross<Q(6,1000)
print('interval K21 on entire closed bracket PASS')
k,_,_=calc(Q(1),7)
print('equal rods x16',16*k)
