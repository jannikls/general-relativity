if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Different-branch comparison to Horowitz and Santos, equation (2.3)."""
from charges import *
if __name__=='__main__':
    h=seed([(1,2,Q(-12)),(-1,-2,Q(-12))])
    b,_=build([h])
    check([h,b])
    F=ein([h,b],3)[0]
    q=-avg(pair(h,F[3]))[0]/avg(pair(h,detuning(h)))[0]
    J=avg((ein([h],2)[0][2][0,0]-tr(bi,ein([h],2)[0][2])*Q(1,2))*Q(1,3))[0]
    print('helical omega2, J2/pi, omega2 in HS units',q,J,q*Q(27,128)/J)
    assert q/J==-Q(4901,1260) and q*Q(27,128)/J==-Q(14703,17920)
