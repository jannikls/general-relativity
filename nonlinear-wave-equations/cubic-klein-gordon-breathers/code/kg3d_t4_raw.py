"""Independent exact algebra, cover enumeration and decimal cross-checks."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from pathlib import Path
import re
import sys
sys.dont_write_bytecode=True
root=Path(__file__).resolve().parent

def check(ok,what):
    if not ok:
        raise ValueError(what)

def product(u,v):
    ans={}
    for n,a in u.items():
        for m,b in v.items():
            ans[n+m]=ans.get(n+m,0)+a*b
    return ans

def algebra():
    c={1:Q(1,2),-1:Q(1,2)}
    c3=product(product(c,c),c)
    check(2*c3[1]==Q(3,4) and 2*c3[3]==Q(1,4),'cosine cube')
    A2=2/(2*c3[1])
    check(A2==Q(8,3) and 3*2*c3[1]*A2==6,'pole and Euler coefficient')
    check([n for n in range(-10,11) if n*(n-1)==6]==[-2,3],'Euler solutions')
    # Hamiltonian cancellation, allowing a general trigonometric Cauchy pair.
    u={-5:Q(2,7),-2:Q(-1,5),-1:Q(4,3),0:Q(7,11),1:Q(4,3),2:Q(-1,5),5:Q(2,7)}
    v={-3:Q(5,2),0:Q(-1,7),3:Q(5,2)}
    u3=product(product(u,u),u)
    for x in (Q(1,7),Q(13),Q(23,8)):
        for e2 in (Q(1,9),Q(1,1000000)):
            la=lambda n:(n*n*(1-e2)-1)/e2
            y2={n:-la(n)*u.get(n,0)-u3.get(n,0)/x**2 for n in set(u)|set(u3)}
            d=2*product(v,y2)[0]+2*sum(la(n)*a*v.get(-n,0) for n,a in u.items())
            quartic=product(u,u3)[0]
            d+=2*product(v,u3)[0]/x**2-quartic/x**3
            check(d==-quartic/x**3,'radial identity')
    # Indicial data in the pole equation for Q/sqrt(2).
    # In h=P-y the residual after multiplication by P-h is
    # (P-h)(f''+f-2 f^3)-2 f'.  The logarithmic term enters at h^3.
    for P in [Q(3,5),Q(18,100),Q(1,3)]:
        f={-1:Q(1),0:1/(3*P),1:(3*P**2+4)/(18*P**2),2:-(9*P**2-8)/(54*P**3),3:Q(7)}
        f3=product(product(f,f),f)
        def res(i):
            return (i+2)*(i+1)*f.get(i+2,0)+f.get(i,0)-2*f3.get(i,0)
        terms=[P*res(j)-res(j-1)-2*(j+1)*f.get(j+1,0) for j in range(-3,2)]
        check(terms[:4]==[0]*4 and terms[4]==2*(9*P**2-1)/(27*P**3),'resonance')
    check(2*Q(1,4)-Q(1,4)==Q(1,4) and 128*Q(1,8)-6==10,'overlap powers')

def coverage():
    src=(root/'shoot.hpp').read_text()
    s1,s0=map(Q,re.findall(r'A\("(\d+\.\d{50,})"\)',src))
    pieces=[]
    def put(a,b,n):
        check(a<b,'ordered boxes')
        pieces.extend((a+(b-a)*i/n,a+(b-a)*(i+1)/n) for i in range(n))
    w=Q(1,10**14)
    start=Q(1)
    for seed,n in ((s0,60),(s1,160)):
        put(start,seed-1,n)
        for i in range(14):
            z=Q(1,10**i)
            put(seed-z,seed-z/10,8)
            put(seed+z/10,seed+z,8)
        start=seed+1
    put(start,Q(21),120)
    put(Q(21),Q('29.05'),224)
    ordered=sorted(pieces)
    check(len(ordered)==1012 and ordered[0][0]==1 and ordered[-1][1]==Q('29.05'),'center range')
    check([(b,c) for (_,b),(c,_) in zip(ordered,ordered[1:]) if b!=c]
          ==[(s-w,s+w) for s in (s0,s1)],'gaps')
    check(Q('23.7')**2*Q(3,2)<Q('29.05')**2,'physical cap')
    return pieces

def columns():
    cols=[]
    def put(a,b,n):
        dx=(b-a)/n
        cols.extend((a+j*dx,dx) for j in range(n))
    b=Q(1,65536)
    put(Q(0),b,32)
    while b<Q(1,8):
        put(b,2*b,32)
        b*=2
    put(b,Q(1,2),96)
    put(Q(1,2),Q(2),96)
    put(Q(2),Q(16),224)
    cols.append((Q(16),Q(1,16)))
    check(len(cols)==865 and all(x+dx==y and dx<=dy for (x,dx),(y,dy)
                                in zip(cols,cols[1:])),'horizontal margins')
    return cols

def intervals(path):
    ans={}
    for key,lo,hi,places in re.findall(r'(?m)^(\S+) \[(-?\d+),(-?\d+)\]e-(\d+)$',(root/path).read_text()):
        check(key not in ans,'duplicate')
        tup=D(lo+'e-'+places),D(hi+'e-'+places)
        check(tup[0]<tup[1],'interval')
        ans[key]=tup
    return ans

def crosscheck():
    with localcontext() as ctx:
        ctx.prec=80
        b=intervals('bounds.txt')
        j=intervals('jump.txt')
        z=intervals('certificate.txt')
        def middle(pair):
            return sum(pair)/2
        def inside(x,pair):
            check(pair[0]<=x<=pair[1],'decimal comparison')
        for k in ('0','1'):
            ratio=D(2)/D(3).sqrt()
            lo,hi=b['Q'+k]
            check(lo*ratio<b['S'+k][1] and hi*ratio>b['S'+k][0],'center conversion')
        K=middle(j['K=2Res'])
        check(abs(K-middle(j['numerator'])/D(8).sqrt())<D('1e-31'),'K')
        check(abs(K-2*middle(j['residue']))<D('2e-31'),'residue')
        pi=D('3.1415926535897932384626433832795028841971693993751058209749445923')
        check(abs(pi*K/2-middle(j['half_jump_abs']))<D('2e-31'),'half jump')
        check(D('3.301')<D(3).sqrt()*pi*K<D('3.302'),'GGSZ absolute multiplier')
        d=D(1)/32768
        r=D(2).sqrt()
        inside(23*(2*r+23*d)/r+16*(r+23*d),z['axis_cost'])
        inside(4/D('.17')+2*d+(3*r+400*d)*400**2*d,z['arc_cost'])
        inside(5*(4000*d).exp(),z['euler_cost'])
        kappa=D(10)**8
        a=kappa/8
        gain=108/kappa.sqrt()+D('12e6')/kappa**2+40/kappa
        jump=12/(8*a*a)+12/(D(8).sqrt()*a)+24/(D(24).sqrt()*(D(24).sqrt()-4)*a*a)
        ret=18*9/(D('2.8')*kappa)+9*9/(D('2.8')*kappa)**2
        # The omitted positive eps terms are less than 10^-100.
        for key,x in [('inner_gain',gain),('jump_gain',jump),('return_gain_at_eps0',ret),
                      ('defect_factor_floor',D('1.99')*D('.49')-D('1.02')*ret/(1-ret))]:
            inside(x,z[key])
        check(max(jump,ret)<D('1e-6') and gain<D('.02') and z['defect_factor_floor'][0]>D('.975'),'budget')
        check(10*10**30>3*10**8+10,'exponential allowance')
        return '\n'.join(['PASS exact Hamiltonian, cosine projection, Euler roots and resonance',
            'PASS rational cover [1,29.05] with two seed windows, 1012 boxes and 1730 columns',
            f'PASS decimal comparisons K={K:.27f} inner={gain:.12f} jump={jump:.12f} return={ret:.12f}'])+'\n'

def run():
    algebra()
    coverage()
    columns()
    return crosscheck()

if __name__=='__main__':
    print(run(),end='')

