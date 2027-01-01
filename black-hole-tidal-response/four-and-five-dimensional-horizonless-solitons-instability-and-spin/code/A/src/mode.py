"""Interval shooting for the smooth radial KK mode. Run only on a numerical host."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import sys
import flint
from flint import arb as A, ctx
ctx.threads = 1
ctx.prec = int(sys.argv[1])
assert ctx.prec in (256,512)
N = 240 if ctx.prec == 256 else 410
# y = (4r-3)w. A y'' + B y' + C y = 0, u=(4 M Omega)^2.
# Local t with r = x + h*t. Coefficients in t of A, hB, h^2 C.
def advance(x,h,u,Y,D):
    a = [x*(x-1)*(4*x-3), (12*x*x-14*x+3)*h, (12*x-7)*h*h, 4*h**3]
    b = [(3-2*x)*h,-2*h*h]
    c = [(2-u*x*x*(4*x-3))*h*h,-u*(12*x*x-6*x)*h**3,
         -u*(12*x-3)*h**4,-4*u*h**5]
    s = int(x == 1)
    assert (not s and a[0]>0) or (s and a[1]==b[0]==h and h>0)
    # Row t^(n-2+s), isolating coefficient n; j is the lag.
    L = 5-s
    den = a[s]
    q = A(3)/4
    rows = []
    norm = A(0)
    for j in range(1,L+1):
        i = j+s
        U,V,W = a[i] if i<=3 else A(0), b[i-1] if i<=2 else A(0), c[i-2] if i>=2 else A(0)
        rows.append((j,U,V,W))
        norm += (abs(U)+abs(V)/N+abs(W)/(N*(N+1))) / (abs(den)*q**j)
    assert norm < 1,(x,h,norm)
    z = [Y] if s else [Y,h*D]
    for n in range(len(z),N+1):
        t = A(0)
        for j,U,V,W in rows:
            m=n-j
            if m<0: break
            t += (U*(m*(m-1))+V*m+W)*z[m]
        z.append(-t/(den*(n*(n-1+s))))
    # For every n>N the same weighted row norm bounds the recurrence.
    # Last L computed values are covered by |z[n]| <= E*q^(n-N).
    E = sum(abs(v) for v in z[-L:]).upper()
    tail = E*q/(1-q)
    dtail = E*(N*q/(1-q)+q/(1-q)**2)
    return sum(z)+A(0,tail), (sum(i*v for i,v in enumerate(z))+A(0,dtail))/h

def grid(i,j):
    # dyadic mesh: 8 steps per doubling of r-1, all nodes exact
    return [1+A(2)**m*(1+A(l)/8) for m in range(i,j) for l in range(8)] + [1+A(2)**j]
def propagate(mesh,u,Y,D):
    for x,x1 in zip(mesh,mesh[1:]):
        Y,D=advance(x,x1-x,u,Y,D)
    return Y,D
def mismatch(rate,both=True):
    u = 16*rate**2
    assert A("0.76") < u < A("0.78")
    y,d = propagate([A(1)]+grid(-4,0),u,A(1),None)
    assert y>0
    right = list(reversed(grid(0,6)+[A(69),A(73),A(77),A(81)]))
    # p=-w'/w lies in [1/2,2] at 81. y=(4r-3)w, w(81)=1.
    out=[]
    for p in ([A(1)/2,A(2)] if both else [A(1)]):
        Y,D=propagate(right,u,A(321),4-321*p)
        assert Y>0
        out.append(d/y-D/Y)
    return out

if __name__ == '__main__':
    print("python-flint",flint.__version__,"FLINT",flint.__FLINT_VERSION__,"bits",ctx.prec,"N",N)
    if sys.argv[2:] == ['search']:
        a,b = A('0.21895'),A('0.2191')
        f=mismatch(a,False)[0].mid()
        for i in range(9):
            g=mismatch(b,False)[0].mid()
            print(i,b,g,flush=True)
            if abs(g)<A('1e-58'): break
            a,b,f=b,(b-g*(b-a)/(g-f)).mid(),g
    else:
        from endpoints import LOWER,UPPER,ROUNDED
        from fractions import Fraction
        assert Fraction(UPPER) - Fraction(LOWER) == Fraction(1, 10**46)
        lo,hi=A(LOWER),A(UPPER)
        assert lo>A("0.2189") and lo<hi and hi-lo<A("1e-44")
        assert abs(lo-A(ROUNDED))<A("5e-41") and abs(hi-A(ROUNDED))<A("5e-41")
        print("r0=1 match=2 outer=81, slopes -w'/w=1/2,2")
        a,b=mismatch(lo),mismatch(hi)
        for t,vals in [(LOWER,a),(UPPER,b)]:
            print("M Omega",t)
            for v in vals: print("left minus right y'/y",v.str(28))
        assert (all(x<0 for x in a) and all(x>0 for x in b)) or (all(x>0 for x in a) and all(x<0 for x in b))
        print("PASS opposite strict signs, rounded M Omega",ROUNDED)
