"""Additional independent checks. Run with python-flint and sympy."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as s
import hashlib,sys
from fractions import Fraction as Rat
from pathlib import Path
from flint import fmpq_mpoly_ctx
def zero(label,v):
    assert s.cancel(v)==0,label
    print(label,'OK',flush=True)
x,Q,a,r,m,w,l=s.symbols('x Q a r m w l')
i=s.I; q=Q**2;D=1-q; C=3/(2*Q); beta=2*q/D; b=2*Q/D
y=x+2;T=D*x+2;t=x+2/D;F=y**3/x-q*y**2-a*a*t*(x-beta)
Delta=r*r-2*r+a*a+q
K=-(r*r+a*a)*w+a*m-beta*w*Delta
for e in [-1,1]:
    # Bilinear transpose in r of XSD (4.6) on exp(i w t r).
    h=i*w*t; j=(1+3*e)*(r-1)-2*i*K
    R=-e*b*w*(r-q)+i*C
    adj=(-Delta*h-Delta.diff(r)+j)*h**2+(R**2+l**2)*h+2*R*R.diff(r)-(3*R-i*e*l)*R.diff(r)
    log=i*w*(r-1-2/x)
    lhs=x*y*(log**2+log.diff(x)+(1/x-1/t+(1-3*e)/y)*log)+w*w*F-2*a*m*t*w-l*l+C*C+b/t*(l-e*C)
    zero('transposed kernel eps='+str(e),s.together(h*lhs+adj))
    g=-1/(2*t)-3*e/(2*y)
    p=(2*D**2*x**3+7*D*x*x+(3-D)**2*x-4*D)/(y*T**2)
    zero('spin potential eps='+str(e),3*e/T+x*y*(g.diff(x)+g*g)+(2*x+2)*g-p)
A,S,M,J=s.symbols('A S M J')
quartic=(r*r+A)**2-J*(r*r-2*M*r+S)
cubic=M*M*y**3-S*x*y**2+2*A*x*y-J*x
zero('discriminant',s.discriminant(quartic,r)-4*J**2*s.discriminant(cubic,x))
V=M*M*y**3/x-S*y*y+2*A*y; rr=M*y/x; dd=rr*rr-2*M*rr+S
zero('branch square', (rr*rr+A)**2-dd*V-(rr*rr+A-y*dd)**2)
zero('stationarity', V.diff(x)-2*(rr*rr+A-y*dd))
# Rational subextremal witness, A(0) admits the positive level sqrt(C^2+4).
# q=2+k(X+1)-4/X^2 fixes a rational X with F'(X)=0.
X=s.Rational(193,100); k=s.Rational(1,10000)
q=2+k*(X+1)-4/X**2;D=1-q;aa=D-k
assert 0<aa<D and s.Rational(92,100)<q<s.Rational(99,100)
T=D*x+2; F=k*x*x+(2+2*D+2*k)*x+8+4*D+4*q*aa/D**2+8/x
assert F.diff(x).subs(x,X)==0
p=(2*D**2*x**3+7*D*x*x+(3-D)**2*x-4*D)/(y*T**2)
H=x*y/F;g=s.diff(s.log(x*y*F),x)/4
V=(p+3/T)/F+H*(g.diff(x)+g*g)+H.diff(x)*g/2
Z=(x-X)/(x+X);f=Z*(1+2*Z/5)
I=-f*V.diff(x)-((H*f.diff(x,2)+H.diff(x)*f.diff(x)/2).diff(x))/2
xx=5
I=I-f*((4-(2*s.sqrt(s.Rational(9,4)+4*q)+3)/T)/F).diff(x)
v=I.subs(x,xx)
print('subextremal witness X k q a^2 x bulk*ds/dx',X,k,q,aa,xx,v,float(v),flush=True)
assert v < -s.Rational(3,100000)
# Approach the all-spin threshold from the failing side. Keep k strictly positive.
qstar=s.Rational(917805523,10**9)
X=s.floor(2*10**12/s.sqrt(2-qstar))/s.Integer(10**12)
k=s.Rational(1,10**14)
q=2+k*(X+1)-4/X**2
assert s.Rational(917805522,10**9)<q<qstar
D=1-q;aa=D-k
assert 0<aa<D
T=D*x+2;F=k*x*x+(2+2*D+2*k)*x+8+4*D+4*q*aa/D**2+8/x
assert F.diff(x).subs(x,X)==0
p=(2*D**2*x**3+7*D*x*x+(3-D)**2*x-4*D)/(y*T**2)
H=x*y/F;g=s.diff(s.log(x*y*F),x)/4
u=s.Symbol('u')
V=(p+4-2*u/T)/F+H*(g.diff(x)+g*g)+H.diff(x)*g/2
Z=(x-X)/(x+X);f=Z*(1+2*Z/5)
I=-f*V.diff(x)-((H*f.diff(x,2)+H.diff(x)*f.diff(x)/2).diff(x))/2
xx=s.Rational(52242,10000)
val=s.Poly(I.subs(x,xx),u)
assert val.degree()==1
bb,cc=val.all_coeffs()
u2=s.Rational(9,4)+4*q
assert bb<0 and cc>0 and (cc+s.Rational(1,10**12))**2<bb**2*u2
print('frontier X k q a^2 x',X,k,q,aa,xx)
print('frontier q and bulk*ds/dx',q.evalf(18),(cc+bb*s.sqrt(u2)).evalf(18),'certified < -1e-12 by rational squaring')
# Re-read independent coefficient files and compare by fraction-free
# polynomial arithmetic. N and B are formal, so this also tests both eta choices.
ctx=fmpq_mpoly_ctx.get(('x','K','X','D','L','B','u'))
x,K,X,D,L,B,u=ctx.gens()
one=ctx.constant(1)
def d(z):return z.derivative(0)
y=x+2;N=K*x**3+L*x*x+B*x+8;T=D*x+2;q=1-D; R=x+X
def read(name):
    with open(name+'.dat') as f:
        count=int(next(f))
        assert count==(2 if name=="base" else 4)
        for _ in range(count):
            a={}
            for _ in range(int(next(f))):
                *k,c=map(int,next(f).split()); assert tuple(k) not in a
                a[tuple(k)]=c
            yield ctx.from_dict(a)
        assert not f.read().strip()
# (f/g)' with arbitrary polynomial pair.
def der(f,g):return d(f)*g-f*d(g),g*g
# H=x² y/N, n=log(yN)'/4. Use the derivative of H f''+H' f'/2 directly.
U=x*x*y; Z=y*N; n=d(Z)
pp=2*q*q*x**3+q*q*x-4*q*x**3-7*q*x*x+4*q*x+4*q+2*x**3+7*x*x+4*x-4
# 16*y*T²*N³ V0, computed with common factors before simplification
V=16*pp*x*N**2+T**2*(x**2*(4*der(n,Z)[0]+n**2)+2*der(U,N)[0]*n)
Vden=16*y*T**2*N**3
for name,j,k,e in [('base',2,5,1),('high',1,3,10),('frontier',2,5,1)]:
    data=list(read(name))
    fn=(x-X)*(k*R+j*(x-X));fd=k*R**2
    fp=d(fn)*R-2*fn; fpp=d(fp)*R-3*fp
    # f_ss = U/N * f'' + H'/2 * f'
    ss=2*U*fpp*N+der(U,N)[0]*fp*R
    ssden=2*k*N**2*R**4
    den=16*k*y**2*T**3*R**5*N**4
    g1=-fn*der(V,Vden)[0]*den
    g2=-der(ss,ssden)[0]*den
    # Divide before testing to avoid unnecessary products.
    dg=fd*Vden**2; dl=2*ssden**2
    assert g1%dg==0 and g2%dl==0
    G=g1//dg+g2//dl
    An=-fn*der(x,N)[0]*den
    Jn=2*fn*der(x,T*N)[0]*den
    assert An%(fd*N**2)==0 and Jn%(fd*(T*N)**2)==0
    A=An//(fd*N**2); J=Jn//(fd*(T*N)**2)
    vm=G-3*J/2; vp=G+4*A+u*J
    HX=2*K*x**2*X**2+8*x+8*X
    f0=k*R+j*(x-X)
    if name=='base':
        for p,v in zip(data,[vm,vp]):
            assert p-HX*T*v==-q*D**2*x**2*f0*X**2*16*y*y*R**3*N**4
    else:
        assert data[:2]==[vm,vp]
        lin=((e-1)*(2*u-3)-6)*A+2*e*q*J
        scale=fn*16*y*y*R**3*T*N**2
        assert lin%scale==0
        ratio=lin//scale
        assert A%scale==0
        assert data[3]==-ratio*(ratio+2*(2*u+3)*(A//scale))
        assert data[2]==16*e*q*HX*T*vm-X**2*16*y*y*R**3*N**2*f0*ratio**2
    print(name,'all coefficients agree',flush=True)
if Path('printed.py').exists():
    sys.argv=['printed','850']
    import printed
    for name,p in printed.DAT.items():
        a={z[:3] for z in p['ks']};b={z[3:] for z in p['ks']}
        assert not a&b
        print(name,'cache intersection',len(a&b))
    for label in ('printed','separate'):
        rows=sorted(Path('leaves_'+label+'.txt').read_bytes().splitlines(keepends=True))
        assert b''.join(rows)==Path('legacy.txt').read_bytes()
        print(label,'same',len(rows),'leaves')

