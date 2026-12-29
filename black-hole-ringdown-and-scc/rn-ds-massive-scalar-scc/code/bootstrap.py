if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Small rational inequalities for Section 9. All decimal literals use exact strings."""
from fractions import Fraction as R

def verify():
    count=0
    def test(value):
        nonlocal count
        if not value: raise ArithmeticError('strip bound '+str(count+1))
        count+=1
    k,Q,L,s=map(R,('.12','.94','.018','.25'))
    a,b=R('.55'),R('.75')
    for cosm in [0,L]:
        def horizon(x):return x*x-2*x+Q*Q-cosm*x**4/3
        test(horizon(R('.65'))>0>horizon(R('.66')))
    # Rational upper bounds on 12^(-2/3), 12^(-5/6) and exp(1/2).
    test(R('.191')**3*144>1 and R('.127')**6*12**5>1)
    term=total=R(1)
    for n in range(1,8):
        term/=2*n
        total+=term
    test(total+term/15<R('1.65'))
    f0=R('.06')*R('.127')
    total_p2=2*R('.06')**2*(s+R(25,36*144))*R(3,2)*R('.191')
    test(total_p2<R('.00054'))
    test((R('.00001')+R('.66')*R('.00054'))/k<R('.004'))
    x=R('.035')
    sig=x-x*x/2+x**3/3
    test(x-x*x/2>R('.034') and sig<R('.0345'))
    test(sig*(1+x)<R('.036'))
    slope=x/R('.36')
    test(sig*(1+x)*slope<R('.0035') and f0+x*slope<R('.012'))
    test(sig+b*R('.036')*slope**2<R('.036'))
    test(R('.002')*sig*R('1.65')<R('.000114'))
    test(R('.000114')/k<R('.00096'))
    test(1-Q**2/a**2-(L+s*R('.1')**2)*b**2>-2)
    d=R('.00048')
    test(R('.615')*R('.034')-d>R('.020'))
    test((b*R('.036')+d)/a<R('.051'))
    test(R('.65')-R('.004')-R('.051')>R('.59'))
    lv=R('.007')
    test((b*R('.004')+d)/a<lv)
    test((d+R('.06')*lv)/a<R('.0017'))
    test(b*R('.0035')+R('.036')*R('.012')<R('.0031'))
    test(R('.1')*(R('.0017')+s*b*2*d/4)<R('.00018'))
    B=R('.0036')
    test((B+R('.006'))/a<R('.018') and f0+R('.018')<R('.026'))
    test((2*R('.06')*lv+d*(1+2*Q**2/a**2))/a**2<R('.014'))
    test(B/a<R('.007') and R('.06')/a<R('.11'))
    test(R('.00018')/a+B*lv/a**2<R('.0005'))
    test(R('.0017')/a+R('.06')*lv/a**2<R('.005'))
    test((2*(2*R('.007')+R('.0005'))*R('.1')+
          (2*R('.11')+R('.005'))*R('.01'))<R('.006'))
    test(R('.036')+R('.014')+R('.006')<R('.5'))
    print('PASS',count,'exact rational bootstrap checks')
if __name__=='__main__':verify()
