if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Symbolic fold, integer endpoints, Bernstein bounds and large-root inversion."""
from fractions import Fraction as R
from math import comb,isqrt
from pathlib import Path
import sympy as sp
from mpmath import mp
import re
def require(p,*msg):
    if not p: raise ValueError(msg)
x,a,t=sp.symbols('x a t')
def derive(fermi):
    # Sum actual signed labels. Extend each m<0 lower limit to 0 and
    # pair the removed segment with the reflected negative-frequency part.
    ans=[0,0]
    for m in ([sp.Rational(-1,2),sp.Rational(1,2)] if fermi else range(-2,3)):
        u=x+m*a
        if fermi: L=u**2*(1+4*x*x)
        else:
            D=[1-t,1+t/2,0][abs(m)]
            H=[1-t,1-t/2,1+t][abs(m)]
            L=sp.Rational(4,9)*u**3*x*(1+x*x)*((4+x*x)*D+((4-m*m)*a*a+u*u)*H-(3*m*a*x*t if abs(m)==1 else 0))
        for j,W in enumerate([-x*L/4,(u/2-x)*L-sp.diff(u*x*L,x)]):
            ans[j]+=W
            if m>0:ans[j]+=(1 if fermi else -1)*sp.integrate(W,(x,-m*a,0))
    out=[]
    for f in ans:
        p=sp.Poly(f.expand(),x)
        value=p.nth(0)
        for (k,),b in p.terms():
            if k==0:continue
            require(k%2==1,k,b)
            value+=b*sp.factorial(k)*sp.zeta(k+1)/(2*sp.pi)**(k+1)*(1-sp.Rational(1,2)**k if fermi else 1)
        out.append(value.expand())
    return out
def vectors(pair,lat):
    result=[]
    for expr in pair:
        p=sp.Poly(expr.subs(t,lat),a)
        require(all(k%2==0 for (k,),v in p.terms()))
        result.append([R(p.nth(i)) for i in range(0,p.degree()+1,2)])
    return result
g=derive(False)
laws={k:vectors(g,t0) for k,t0 in [('pole',1),('mean',0),('equator',sp.Rational(-1,2))]}
laws['nu']=vectors(derive(True),0)
laws['quadrupole']=vectors([p.coeff(t) for p in g],0)
def verify_table(file,keys):
    lines=[l for l in Path(file).read_text().splitlines() if re.match(r'^\|\s*\d\s*\|',l)]
    require(len(lines)==6)
    for i,l in enumerate(lines):
        nums=[R(z.strip().replace('−','-')) for z in l.split('|')[2:-1]]
        require(nums==[laws[k][j][i] for j in [0,1] for k in keys],l)
verify_table('flux/coefficients.md',['mean','quadrupole'])
verify_table('tower/endpoints.md',['pole','equator'])
for name,(f,h) in laws.items():print(name,*(' '.join(map(str,v)) for v in [f,h]),sep=' | ')
def at(f,y):return sum(c*y**i for i,c in enumerate(f))
def enclose(f,l,r):
    return [sum(fn(c*l**i,c*r**i) for i,c in enumerate(f)) for fn in [min,max]]
def sr(y,up=0):
    D=10**100
    return R(isqrt((y*D**2).__floor__())+up,D)
def fl(r,digits):
    b=10**digits
    return (r*b).__floor__()
def fmt(r,digits=50):
    v=fl(r,digits)
    return ('-' if v<0 else '')+str(abs(v)//10**digits)+'.'+str(abs(v)%10**digits).zfill(digits)
floor_rows=[]
for host in ('arm','linux1','linux2'):
    lines=Path('flux/evidence/'+host+'-arb.log').read_text().splitlines()
    floor_rows.append([r.split()[1:] for r in lines if r.startswith('floor55')])
for name in ['pole','mean','equator','nu']:
    f,h=laws[name]
    require(sum(v*w<0 for v,w in zip(f,f[1:]))==1 and f[0]<0<f[-1])
    l,r=R(0),R(5)
    for i in range(310):
        q=(l+r)/2
        if at(f,q)>0:r=q
        else:l=q
    require(at(f,l)<0<at(f,r))
    al,ar=sr(l),sr(r,1)
    g0,g1=enclose(h,l,r)
    m,M=enclose([2*i*c for i,c in enumerate(f) if i],l,r)
    dl,dr=m*al,M*ar
    require(dl>0 and g1<0)
    u,v=-g1/dr,-g0/dl
    for key,lo,hi in [('alpha',al,ar),('lambda',sr(l/(1+l)),sr(r/(1+r),1)),('F1',g0,g1),('Fprime',dl,dr),('dalpha',u,v),('dlambda',u/sr((1+r)**3,1),v/sr((1+l)**3))]:
        require(fl(lo,55)==fl(hi,55) and lo>R(fl(lo,55),10**55),key)
        for rows in floor_rows:require(rows.count([name,key,str(fl(lo,55))])==2,name,key)
        print(name,key,fmt(lo),'+ (0,1e-50)')
        if key in ['dalpha','dlambda']:require(fmt(lo) in Path('flux/coefficients.md').read_text())
print('All 144 floors and all 8 printed slopes agree.')
# Exact rational Bernstein control points from powers of z via change of basis.
def lower(f,l,r):
    y=l*l; v=r*r-y
    b=[sum(c*comb(i,j)*y**(i-j)*v**j for i,c in enumerate(f) if i>=j) for j in range(len(f))]
    return min(sum(b[j]*R(comb(i,j),comb(len(f)-1,j)) for j in range(i+1)) for i in range(len(f)))
def affine(name,s,d,B):
    f,h=laws[name]
    z=[s*(p+d*q) for p,q in zip(f,h)]
    z[0]-=B
    return z
lo,hi,D=R('.85'),R('1.07'),R('.005')
for k,limits in [('pole',('-26.12','-11.95')),('equator',('-10.09','-4.83'))]:
    h=laws[k][1]
    mn,mx=lower(h,lo,hi),-lower([-x for x in h],lo,hi)
    require(R(limits[0])<mn<=mx<R(limits[1]))
    print('G control',k,float(mn),float(mx))
for constant,cut,budget in [(0,R('.936'),R('.03')),(100,R('.98'),R('3.2')),(190,R('.98'),R('6.023'))]:
    for d in ([0,D] if constant else [0]):
        B=d*budget if constant else budget
        margins=[lower(affine('pole',1,d,B),cut,hi),lower(affine('equator',-1,d,B),lo,cut),
                 at(affine('pole',-1,d,B),lo**2),at(affine('equator',1,d,B),hi**2)]
        require(min(margins)>0)
        print('separator',constant,d,*map(float,margins))
mp.dps=90
for lam,den in [('.69',500),('.69',300),('.7073',1000000),('.7073',10000)]:
    y=R(lam)**2/(1-R(lam)**2); d=mp.mpf(1)/den
    for name in ['pole','equator']:
        f,h=[at(p,y) for p in laws[name]]
        e=100*d*d*(1-mp.log(d))
        w=mp.mpf(f.numerator)/f.denominator+d*h.numerator/h.denominator
        print('ray',lam,float(d),name,float(f),float(h),float(w-e),float(w+e))
        require(w-e>0 if (name=='pole' or (lam=='.7073' and d<mp.mpf('.00001'))) else w+e<0)
def ratio(row):
    d,a=map(float,row[1:3])
    return [(float(row[j])-float(at(laws[k][0],a*a))-d*float(at(laws[k][1],a*a)))/(d*d*(1-mp.log(d))) for j,k in [(11,'mean'),(12,'pole'),(13,'equator')]]
test=[line.split() for line in Path('flux/evidence/qrscan.log').read_text().splitlines() if line.startswith('env ')]
require(len(set((l[1],l[2]) for l in test))==25)
for j in range(3):print('grid maximum',j,float(max(abs(ratio(l)[j]) for l in test)))
for line in Path('flux/evidence/edge.log').read_text().splitlines()+Path('flux/evidence/alt.log').read_text().splitlines()[-1:]:
    print('edge',line.split()[4:9],*map(float,ratio(line.split())))
# Independent high-mass inversion with W_{-1}.  electron = k*M*exp(-s*M)
h,c,G,e,eps,Ms,me=map(mp.mpf,['1.054571817e-34','299792458','6.67430e-11','1.602176634e-19','8.8541878128e-12','1.98841e30','9.1093837015e-31'])
P=mp.sqrt(h*c/G); z=e/mp.sqrt(4*mp.pi*eps*h*c)
s0=mp.pi*me**2*Ms/(P**3*z); K=(z*Ms/P)**3/(16*mp.pi**3*s0**2)
def mass(s,k,target,n=1):
    m=-n*mp.lambertw(-s/n*(target/k)**(mp.mpf(1)/n),-1)/s
    require(abs(k*m**n*mp.exp(-s*m)/target-1)<mp.mpf('1e-76'))
    return mp.nstr(m,18)
print('constants',mp.nstr(1/s0,18),mp.nstr(z*Ms/P,18))
for q,C in zip(['.99','.992','.995','.998','.999','.999'],['1.688e-9','9.932e-10','1.278e-10','1.449e-12','5.723e-14','5.712095e-14']):
    q=mp.mpf(q);d=mp.sqrt(1-q*q);s=s0*(1+d)**2/q
    target=mp.mpf(C)*d**2/(1-d)**4; factor=q**5/(1+d)**4
    print('axis',q,C,mp.nstr(factor,12),mass(s,K*factor,target),mass(s,K,target))
nu=laws['nu'][0]
c6=max(-at(nu,R(i,100)**2) for i in range(174))
for p,C in [(10,R('.0665')),(6,c6)]:
    target=mp.mpf(C.numerator)/C.denominator/mp.pi**2*(2*mp.pi*(P/Ms)**2)**p
    print('corner',p,float(C),mass(s0,K,target,2*p+1))
print('PASS')
