"""Cross-check endpoint bounds from the flux angular data by Bernstein control points."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from math import comb
from fractions import Fraction as F
import sys
from flint import ctx,arb,fmpq
ctx.prec=int(sys.argv[1])
ctx.threads=1
def r(x):
    v=F(x)
    return arb(fmpq(v.numerator,v.denominator))
def show(x):return x.str(16)
rows=[list(map(F,z.split())) for z in [
 '-59/5544 0 -1019/2772 0',
 '-223/3240 -113/3780 -2153/756 -757/567',
 '-1457/11340 -31/324 -39677/5670 -10063/1890',
 '1/135 1/270 -23/5 -1139/270',
 '671/3780 641/3780 3319/1890 3193/1890',
 '52/567 205/2268 1816/2835 239/378']]
def poly(d,t):
    return [r(a+t*b)+d*r(c+t*e) for a,b,c,e in rows]
def value(d,t,x):
    return sum(c*x**(2*i) for i,c in enumerate(poly(d,t)))
def coeff(d,t,start,end):
    # y^k=((1-z)start^2+z end^2)^k, elevate by (1-z+z)^(5-k)
    u,v=start**2,end**2
    p=poly(d,t)
    for i in range(6):
        yield sum(c*sum(comb(k,j)*comb(5-k,i-j)*u**(k-j)*v**j
                    for j in range(max(0,i+k-5),min(k,i)+1)) for k,c in enumerate(p))/comb(5,i)
lo,hi,mid1,mid2,D=map(r,['.85','1.07','.936','.98','.005'])
P,E=1,F(-1,2)
print('cone',ctx.prec)
print('log bound',show(D*(1+(1/D).log())))
assert D*(1+(1/D).log())<r('.0317')
for flag,mid in [('weak',mid1),('env',mid2)]:
    for d in ([r(0)] if flag=='weak' else [r(0),D]):
        err=r('.03') if flag=='weak' else 190*r('.0317')*d
        margins=(min(coeff(d,P,mid,hi))-err,-max(coeff(d,E,lo,mid))-err,
                 -value(d,P,lo)-err,value(d,E,hi)-err)
        print(flag,'d',show(d),'pole-right equator-left pole-left-end equator-right-end',*[show(x) for x in margins])
        assert all(x>0 for x in margins)
print('weak at .936',show(value(0,P,mid1)),show(value(0,E,mid1)))
for gap in ('.005','.002','.001','.0001'):
    d=r(gap)
    x,y=lo,hi
    for _ in range(120):
        z=(x+y)/2
        w=value(d,P,z)+value(d,E,z)
        if w>0:y=z
        else:
            assert w<0
            x=z
    for a in ([r('.98293'),x] if gap=='.005' else [x]):
        limit=min(value(d,P,a),-value(d,E,a))/(d*d*(1+(1/d).log()))
        print('point',gap,show(a),'strict C below',show(limit))
        if gap=='.005':assert limit>327
for q in (r('.5'),r('.05'),r('.99995').sqrt()):
    a=r('.005') if q>r('.9') else r('.6')
    d=(1-a*a-q*q).sqrt(); rm=1-d
    z=rm/a
    print('radius Q',show(q),'rm',show(rm),'ratios .55 .60 safe rho^-2',*[show(x) for x in
          (r('.55')*d/rm,r('.6')*d/rm,min(r('.55')*d,r('.45')*rm)/rm,(z+(1+z*z).sqrt())**(-2))])
    if q<r('.1'):assert r('.55')*d>2*rm
    else:assert r('.6')*d<rm
print('cone and geometry PASS')
