if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
from charges import *
def cross():
    (a,_),_=read('A2')
    (d,_),_=read('B2')
    (u,v),_=read('D2')
    shear=plus(u,scale(a,-1))
    check([u,v])
    F=ein([u,v],3)[0][3]
    def rate(k):
        N=avg(pair(k,detuning(k)))[0]
        return -avg(pair(k,F))[0]/N
    q=Q(-407,35840)
    print('A and D projections',rate(a),rate(shear))
    assert rate(a)==q-Q(4,3)*(rate(shear)+q*Q(4,3))
    return rate(shear)+q*Q(4,3)-q
if __name__=='__main__':print('b',cross())
