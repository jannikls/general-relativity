"""Small-frequency estimates and rotating zero, checked by exact fractions."""
from fractions import Fraction as F
def check():
    if not __debug__: raise RuntimeError("Enable assertions")
    b,s,v,r,z,j,g,l = map(F,('.072','.51','1.02','4.5','.015','.36','1.036','1.102'))
    assert (7-b)**2 < 48
    assert (4-2*b)*s**2 > 1 and (4-2*b)*v**2 > 4
    assert 2*(1+b)*(v+2*s) < r
    assert 2*F('.01')**2 < z*z and 2*F('.25')**2 < j*j
    assert s*r*z+s*s*z*z < g-1 and (1+b)*v+s*z < l
    assert (2-g)**2-(g-1)**2 >= F('.928')
    assert 2*(1-b)*(2-g) >= F('1.78')
    assert 2*(g+s*s)*(g-1)<F('.094')
    assert 8*z*l*s**3*g*(5*g+6*s*s) < F('.13')
    assert 96*g*z*z*s**6 < F('.001')
    assert 96*g*b*l*l*s*s < 2*F('.928')*F('1.78')
    assert 144*z*l*s**6*(z*l+2*b*s) < F('.004')
    assert 144*j*j*s**8 < F('.09')
    assert F('.928')**2-F('.094')**2-F('.225')>F('.62')
    print("PASS normalized Re(C)/A^4 > 0.62 on the specified complex rectangles")
    a,k=F('0.000001'),F('0.00021')
    eps,H=12*a+4*a*a,(1+a)*(4*k+k*k)
    t=F('.00086')
    assert eps+2*H<6 and eps+H+k*k+2*a<t
    delta=t*(10+t)+2*a*(4+t)+12*a
    rem=8*k*k*(4+t)*(5*(4+t)+6)+96*(4+t)*(1+a)*k*k+144*k*k*(k*k+2*a)
    assert delta<F('.009') and rem<F('.001')
    assert delta*(48+delta)+rem<F('.44')<2<144*F('.1')*F('3.9')
    print("PASS rotating m=0 disk |M omega - 2i| <= 1/10, |D-576| < 0.44")
if __name__=='__main__':check()
