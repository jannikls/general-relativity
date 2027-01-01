"""Specialize the computed operator itself, then check the flat series over Q."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys
if 'polar' not in sys.argv:sys.argv.append('polar')
from check import *
from flint import fmpq_poly as Poly, arb
from math import factorial
# Independent variables after substitution are c, sigma, x=chi, and the couplings.
# q becomes c. L and h are eliminated. f is the unit-amplitude equal-source Green function.
X=var('X')
def dx(poly):
    ans=P()
    for (i,j,d,m,h),z in poly.items():
        assert not h and not d
        if i:ans+=P({(i-1,j,0,m,()):i*z})*(q*q-1)
        if j:ans+=P({(i+1,j,0,m,()):j*z})
        if 'X' in m:
            ans+=P({(i,j,0,m[:m.index("X")]+m[m.index("X")+1:],()):z*m.count('X')})
    return ans
def shock(z,profile):
    table={'h':q,'f0000':profile,'f0100':dx(profile),'q01':q*q-1,'q02':P(),'L':(1-q*q)*s**-2}
    res=P()
    for (i,j,d,m,h),w in z.items():
        assert not h and not d
        term=q**i*s**j*w
        for k in m:
            if k.startswith('_'):term*=var(k)
            elif k in table:term*=table[k]
            else:
                assert k[0]=='f' and int(k[3:])>0,k
                term=P()
        res+=term
    return res
green=-X*q-1
assert dx(dx(green))+2*(1-q*q)*green==P()
assert dx((1-q*q)*s**-2)==P()
for addition in [P(),q,3*q]:
    profile=green+addition
    assert [shock(z,profile) for z in rawF]==[one,P()]
    # Divide by the common conversion -1/(2c), using the p coefficient
    # without background terms (the vacuum p term is quadratic in v or linear).
    gr=split(free[4])[4,0,1,0,0]
    gr=P((k,z) for k,z in gr.items() if not k[2])
    assert -2*q*shock(gr,profile)==profile
    expected=refl(scale(g,24*(1+5*q*q)*s**-4))
    check(mat(lambda i,j:-2*q*shock(entry(V1,i,j,1),profile),range(2)),expected,'normalized shock, dipole '+str(addition))
    e1=4*q**4
    e2=(3*q*q-1)**2
    for i,ev in enumerate((e2,e1)):
        ev0=-q**4*s**6*shock(coefficient(entry(V2,i,i,3),'_a',2),profile)*Q(1,72)
        assert ev0*q*q==ev,(ev0,ev)
    assert not shock(coefficient(entry(V2,0,1,3),'_a',2),profile)
# t=theta. All analytic series after extracting log(2/t).
t0=Poly([0,1])
cut=12
def clip(z):return Poly([z[i] for i in range(cut)])
def inv(z):
    assert z[0]==1
    return clip(sum((1-z)**j for j in range(cut)))
def logunit(z):
    assert z[0]==1
    return clip(-sum((1-z)**j/j for j in range(1,cut)))
cos=Poly([Q((-1)**(n//2),factorial(n)) if n%2==0 else Q(0) for n in range(cut)])
sinc=Poly([Q((-1)**(n//2),factorial(n+1)) if n%2==0 else Q(0) for n in range(cut)])
reg=clip(cos*logunit(clip((1+cos)*inv(sinc)/2))-1)
splitb=clip(24*(1+5*cos**2)*inv(sinc)**4)
assert clip(cos**2+(t0*sinc)**2)==1
assert reg[0]==-1 and reg[2]==-Q(1,12) and cos[2]==-Q(1,2)
assert splitb[0]==144 and splitb[2]==-24
print("Q series mod theta^12: multiplier of log(2/theta)",cos)
print("regular",reg,"b_arc^4 splitting",splitb)
# CEMZ Wirtinger derivative repeated on -log|beta|.
d4=-Q(1,2)*(-1)*(-2)*(-3)
assert d4==3 and d4*48==splitb[0]
ctx.prec=160
def vals(x):
    c=x.cos()
    f0=c*((1+c)/x.sin()).log()-1
    crit=f0*x.sin()**4/(24*(1+5*c*c))
    flatc=x**4*((2/x).log()-1)/144
    return f0,crit,crit/flatc
for z in [Q(1,100),Q(1,10),Q(2,5)]:
    f0,w0,r0=vals(arb(z))
    assert 0<r0<1
    print("angle",z,"critical",w0.str(16),"arc ratio",r0.str(16))
lo,hi=Q(1,2),Q(3,5)
for _ in range(88):
    mid=(hi+lo)/2
    if vals(arb(mid))[0]>0:lo=mid
    else:hi=mid
assert vals(arb(lo))[0]>0 and vals(arb(hi))[0]<0
print("root radians rational bracket",lo,hi,"degrees", (arb(lo)*180/arb.pi()).str(18))
print("PASS normalized shock and flat leading terms")
