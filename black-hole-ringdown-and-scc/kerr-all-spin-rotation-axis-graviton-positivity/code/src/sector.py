"""Fresh differential tests. Compare the sectoral expression, including formal
interior solutions outside the regular sector. Check signs of the ray bound."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from mpmath import mp
import sys,random
mp.prec=int(sys.argv[1])
random.seed(1174)
worst=mp.mpf(0)
for i in range(400):
    m=random.randint(-10,13)
    c=mp.mpf(random.uniform(0,40));x=mp.mpf(random.uniform(-.999,.999))
    def f(t):
        return (1+t)**(mp.mpf(m+2)/2)*(1-t)**(mp.mpf(m-2)/2)*mp.exp(c*t)
    expected=m*(m+1)-2*c*(m+2)+2*c*(m-1)*x
    actual=-mp.diff(lambda z:(1-z*z)*mp.diff(f,z),x)/f(x)+(m*m+4-4*m*x)/(1-x*x)+c*c*(1-x*x)-2*c*m-4*c*x
    worst=max(worst,abs(expected-actual))
assert worst<mp.mpf(2)**(25-mp.prec)
print(mp.prec,'400 sectoral differential tests',mp.nstr(worst,8))
for s in [-1,1]:
    w=mp.mpc('.01',s*mp.mpf('.01'))
    print('Im w sign',s,'Re i/g^2 at e=p=0',mp.re(1j/(w*w)))
print('PASS')
