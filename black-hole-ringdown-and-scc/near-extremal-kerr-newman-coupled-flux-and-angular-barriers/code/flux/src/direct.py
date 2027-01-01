"""Direct pre-integration-by-parts variation. Enclose truncated quadrature plus a real tail."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from reconstruct import laws,ev,ctx,A,Q
from flint import acb as C
data=laws()
ctx.threads=1
def direct(a,t,fermion):
    pi=A.pi()
    total=A(0)
    assert a>=0 and a<=2
    for m in ([-A(1)/2,A(1)/2] if fermion else range(-2,3)):
        def f(s,analytic):
            x=s-m*a
            if fermion:
                n=1/((2*pi*x).exp()+1)
                return -s*s*(x*x+A(1)/4)*n*(4*x-2*s+8*pi*s*x*(1-n))
            u=(-pi*x).exp()/(2*pi*(C(0,1)*x).sinc_pi())
            if not m:g=(4+x*x+4*a*a+s*s)*(1-t)
            elif abs(m)==1:g=(4+x*x)*(1+t/2)+(3*a*a+s*s)*(1-t/2)-3*m*a*x*t
            else:g=s*s*(1+t)
            return -s**3*(1+x*x)*g*u*(4*x-2*s+8*pi*s*(x+u))/9
        z=C.integral(f,0,30,abs_tol=A('1e-49'),rel_tol=A('1e-49'))
        assert z.imag.contains(0)
        total+=z.real
    tail=10**8*30**9*(-2*pi*26).exp()/(2*pi-A(9)/30)
    return total+A(0,tail)
for bits in [256,512]:
    ctx.prec=bits
    for alpha,name,t in [(Q(19,20),'pole',1),(Q(107,100),'equator',Q(-1,2)),(Q(0),'mean',0),(Q(7,4),'nu',0)]:
        check=direct(A(alpha),A(t),name=='nu')
        exact=A(data[name][1](alpha**2))
        print(bits,name,alpha,check.str(49),'difference',(check-exact).str(5),flush=True)
        assert (check-exact).contains(0) and check.rel_accuracy_bits()>135
