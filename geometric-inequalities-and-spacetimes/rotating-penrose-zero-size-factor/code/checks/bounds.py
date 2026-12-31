if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
"""Remote-only. Exact rational arithmetic, integer square roots and Taylor remainders. No FLINT."""
from fractions import Fraction as F
from math import isqrt, factorial
import socket
print(socket.gethostname())
Q=10**30
def down(x): return F(isqrt(x.numerator*Q**2//x.denominator),Q)
def up(x): return down(x)+F(1,Q)
def report(k,v):
    # Truncate down, with the exact comparison being made on rationals above/below.
    i=v.numerator*10**17//v.denominator
    print(k, '%d.%017d'%divmod(i,10**17))
H=F(1,2)
j=F(79,250); c=F(311,500); d=F(6401,10000); a=F(49,200)
bins=[6332,6314,6293,6270,6246,6220,6193,6163,6116,6068]
assert F(sum(bins),100000)==F('0.62215')>c
assert c*(1+2*j*j)<1
for t in [j,H]:
    gap=t-(H+c*t*t)**2
    assert gap>0
    report('BKS minus squared linear at '+str(t),gap)
for m in [H+c*j*j,down(j)]:
    share=m/up(H**2+j**2)
    assert share>F('0.9503')
    report('split mass ratio lower',share)
assert d-a*H**2==F('0.57885')>F('0.57')
b=F('0.57')**2-a
assert b==F('0.0799')
inc=b/160000**2
assert 1-F(130,400)>d+inc>F('0.640100000003')
report('quadratic floor available at join',d+inc)
# Dependence checks: either one of these weaker one-term estimates alone is insufficient here.
assert (H**2+d*H**2)<F('0.9503')**2*(H**2+H**2)
assert (H+c*F(1,100))**2<H**2+d*F(1,100)
# Sum the return-window lower bound by flooring the square root of the entire rational summand squared.
for n in (256,1024):
    G=F(0)
    for k in range(n):
        X=F(2*k,n)**2; Y=F(2*(k+1),n)**2
        G+=F(5,n)*down(X*(2+X)*(1-Y/4)/(1+Y)**3)
    assert 2*G**2>F('7.05')
    report('window lower '+str(n),2*G**2)
eplus=sum(F(1,factorial(i)) for i in range(10))+F(11,10*factorial(10))
assert 8*12*(1+eplus)<360
# log(1+t)>t-t^2/2 (strict). Test both shell divisions exactly.
assert 2*(F(1,5)-F(1,50))==F('.36') and 2*(F(1,10)-F(1,200))==F('.19')
assert F(360)/F('.36')==1000 and F(360)*2/F('.19')<4000
assert 2*108+36*4//2<=301 and 54+F(81,2)<=95 and F(81,2)<=41
assert 2*36*12*2==1728 and 6*1728==10368<102**2
assert 16==F(4,3)*8*F(3,2) and 13824==1152*8*F(3,2)
assert 301*8+95*1000==97408<97500 and 36**2*3*8*4<353**2
assert 2*4000*F(3,2)==12000
# s=sqrt(j), divide through by s and bound all increasing terms at the endpoint.
s=F(1,340)
Es=(24*50+204+F(97500,50))*s+353/down(F(50))
assert Es<60 and 353**2<50**3
Bs=up(800*(F(2,3)+60*s)+13824*s*s)
Gs=12000*s**3+F(3,2)*(60+26)
assert Bs<26 and Gs<130 and 130*s>1-c
report('E/s upper',Es);report('B*/s upper',Bs);report('gamma/s upper',Gs)
assert (1-c)*130**2<19**3
# z=j^(2/3). Check the full bootstrap, including the coarse gamma<=1 use.
z=F(1,12000)
assert 2400*z+204*up(z)+975<978
E=978*z+F(353,10)*up(z)
Bz=up(1600*(F(2,3)+E)+13824*z)
assert E<F('.404') and Bz<44
assert 12000*z**2+F(3,2)*(978+44)<1535 and F(3,2)*F(353,10)<53
p=(53+up(F(53**2+4*1535)))/2
assert p**2<6000 and 6000*z>1-c
report('E upper',E);report('B*/z upper',Bz);report('bootstrap root squared upper',p**2)
print('Exact-rational bounds PASS; displays rounded down to 17 places')
