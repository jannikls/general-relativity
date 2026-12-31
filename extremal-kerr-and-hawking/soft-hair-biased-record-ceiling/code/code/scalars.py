"""Independent scalar checks and transfer from the sphere. python-flint."""
from flint import arb as R,acb as C,ctx
import sys
if not __debug__:raise RuntimeError('assertions disabled')
ctx.prec=int(sys.argv[1]);ctx.threads=1
pi=R.pi();one=R(1)
print('scalar checks bits',ctx.prec)
def show(label,x):print(label,x.str(23))
def kernelcheck(S):
    # Direct G(v) integral on a log interval, distinct from Taylor GL in certify.py.
    # G=log(1+n)+n log(1+1/n) with n rationalized.
    def f(t,analytic):
        u=t.exp();v=S/(pi*u)**2
        n=2*v/(1+(1+4*v).sqrt(analytic=analytic))
        return u*((1+n).log(analytic=analytic)+n*(1+1/n).log(analytic=analytic))
    tol=R(2)**(-96)
    val=sum(C.integral(f,i,i+4,rel_tol=tol,abs_tol=tol) for i in range(-80,80,4))
    A=R(-80).exp();B=R(80).exp()
    lower=A*(2+(1+S.sqrt()/(pi*A)).log())
    upper=S/(pi*pi*B)*(3+(1+(pi*B)**2/S).log())
    assert val.imag.contains(0)
    ans=val.real+R(0).union((lower+upper).upper())
    diff=ans-pi*S.sqrt()/2
    show('direct G S='+S.str(5),ans);show('residual',diff)
    assert diff.contains(0) and abs(diff)<R('1e-23')
for S in [one,R(13)/7,R(25)]:kernelcheck(S)
# Non-Gaussian obstruction, a scalar instance of the measured KL inequality.
mu=R(3);var=R(8);price=R(4);P=R(5);g=R('0.5')
t=(2*g*abs(mu)+2*var*price+2*var*P+1)/g**2+1
gap=(g*t-mu)**2/(2*var)-price*t-P
show('homodyne mean KL gap',gap);assert gap>0
# Two-dimensional Gaussian log ratio. D=E|z|^2 / 2. Optimal Gaussian charge.
c=R('1.37');k=R('19.1');eta=R('1.00001');d2=4*pi/c;D=eta*d2/12
exact=(1+k*D).log();correct=(1+k*eta*pi/(3*c)).log();wrong=(1+k*eta*pi/(6*c)).log()
assert (exact-correct).contains(0) and exact>wrong
show('3c minus 6c test',exact-wrong)
# Spherical cover: six faces, four edges per face, both sides, cap ends.
N=R(25)*10**24;Rmin=R(14)*10**11;ell=R(14)*10**9
assert N>4*pi*Rmin**2
t=R('0.00032');margin=R('0.00030')
D=R(2).sqrt()*t
assert (one/3).acos()<R('1.24')
tube=24*(2*R('1.24')*D+2*pi*D**2)/(4*pi)
A=(1+tube)*(1+2*margin)**2*(D*(1+2*margin)).exp()
show('sum effective square area/N',A);assert A<R('1.004')
assert (1/R(3).sqrt()+1)/2-D*(1+2*margin)>R('.77')
g2=24*2*R('1.5')**2/R('.77')**2
lap=R(24).sqrt()*12/R('.77')**2+3*g2
assert g2<183 and lap<650
h=t*margin*ell
norm=(1+2*183/h**2+(2*R(183).sqrt()/h+650/h**2)**2)/(1-2/ell**2)
show('squared norm factor',norm);assert norm<R('1.0007')
# Entropy of all low real modes for N >= floor, decreasing per N.
low=ell**2*(2+3*N.log())/N
show('low per N',low);assert low<R('0.0014')
plane=R('3.479151')
high=plane*(R('1.004')**2*R('1.0007')).root(3)
show('high per N',high)
finite=high+R('0.0014')
show('finite ceiling',finite)
B=R('3.492')
assert finite<B and N*B<10**26
for x in [R('4.65461'),R('3.768230'),plane,B]:
    show('U',x);show('1/U^3',1/x**3);show('gain',(R('110.3295168')/x)**3)
assert 1/B**3>R('0.02348') and (R('110.3295168')/B)**3>30000
show('bracket',plane/R('1.53795'))
show('planar H0 limit',plane*(R('1.02')**2*10**90/(R('.98')*16)).root(3))
print('PASS')
