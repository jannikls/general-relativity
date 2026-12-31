"""Differentiate a certified 14-node Lagrange interpolant using exact rationals."""
from fractions import Fraction as F
import math,re,sys
from verify import Ball,ball,read,root,check_panels
def mult(v,f):
    return Ball(min(v.lo*f,v.hi*f),max(v.lo*f,v.hi*f))
def measure(t):
    check_panels(t)
    b,a=t.splitlines()[0].split()
    S=ball(t.splitlines()[1].removeprefix('S '))
    T=t.split('FINAL ')[1].splitlines()[0]
    assert T.split()[0]==b and 'FAIL' not in t and 'INCOMPLETE' not in t
    exact=ball(T.split(' ',1)[1].split(' opt=')[0])
    assert exact.lo<=F(a)<=exact.hi
    assert t.count('PLAN 259 ')==1 and t.count('FINAL ')==1
    assert re.findall(r'^TAIL (\d+) (-?2) ',t,re.M)==[(str(l),str(m)) for m in (2,-2) for l in range(2,24)]
    v=ball(t.split('initial=')[1].splitlines()[0])
    assert v.inside('-5e-13','5e-13') and v.lo<0<v.hi
    cells=[line for line in t.splitlines() if line.startswith('CELL ')]
    assert sorted(int(c.split()[1]) for c in cells)==list(range(259))
    v=sum((ball(c.split('value=')[1].split(' rad=')[0]) for c in cells),v)
    raw=Ball(ball(T.split(' lo=')[1].split(' hi=')[0]).lo,ball(T.split(' hi=')[1]).hi)
    opt=ball(T.split(' opt=')[1].split(' raw=')[0])
    assert raw.overlap(ball(T.split(' raw=')[1].split(' lo=')[0]))
    assert raw.overlap(v-S) and (raw+S).overlap(opt) and v.overlap(opt)
    assert raw.lo<=raw.hi and (raw+S).hi-(raw+S).lo<F('1.3e-12')
    u=F('1e-14')
    return (int(b),(F(a)-F('.949211779505'))*10**12),raw+S+Ball(-u,u)
xs=sorted(v*x for v in [-1,1] for x in [9,27,45,60,72,80,84])
def lagrange(x):
    p=[F(1)]
    for y in xs:
        if x==y:continue
        p=[(a-y*b)/(x-y) for a,b in zip([0]+p,p+[0])]
    return [(i+1)*v*10**12 for i,v in enumerate(p[1:])]
def bernstein(d,start):
    # Polynomial in t, transformed by t=15*y+start on [0,1].
    N=len(d)-1
    c=[sum(d[j]*math.comb(j,i)*15**i*start**(j-i) for j in range(i,N+1)) for i in range(N+1)]
    return [sum(c[i]*F(math.comb(k,i),math.comb(N,i)) for i in range(k+1)) for k in range(N+1)]
matrix={x:sum([bernstein(lagrange(x),s) for s in range(-45,45,15)],[]) for x in xs}
assert all(sum(matrix[x][j] for x in xs)==0 and sum(x*matrix[x][j] for x in xs)==10**12 for j in range(78))
R=F('2e-8')
D=F('45e-12')
M=2*10**21
# Bound the nodal polynomial in pairs of symmetric factors.
squares=[(k*F('1e-12'))**2 for k in xs if k>0]
factors=[max(v,D**2-v) for v in squares]
err=M*R/(R-D)*math.prod(t/(R**2-v) for t,v in zip(factors,squares))
err*=1/(R-D)+sum(2*D/t for t in factors)
assert err<F('.00121')
def check(texts,b):
    pts={}
    for txt in texts:
        for t in txt.split('BEGIN ')[1:]:
            if t.split()[0]!=str(b):continue
            (p,k),v=measure(t)
            assert k not in pts
            pts[k]=v
    assert set(pts)==set(xs)
    v=[sum((mult(pts[x],matrix[x][j]) for x in xs),ball('0')) for j in range(78)]
    hull=Ball(min(u.lo for u in v),max(u.hi for u in v))
    full=hull+Ball(-err,err)+Ball(F('-1e-6'),F('1e-6'))
    print('INTERPOLANT',b,hull.show(8),'remainder',Ball(0,err).show(9),'optical derivative',full.show(7))
    print('RAW_D',b,(full-Ball(F('-6.164'),F('-6.163'))).show(7))
    assert hull.inside('.9259','1.2782') and full.inside('.90','1.30')
    return pts,full
def ties():
    log=read('ties-linux-A.log')
    assert log.count('BEGIN ')==4 and log.count('FINAL ')==4 and 'virtual_limit_KiB=1800000' in log
    assert 0<int(log.split('maxrss_kib=')[1])<1800000
    values={}
    for t in log.split('BEGIN ')[1:]:
        (p,k),v=measure(t)
        A=t.split('FINAL ')[1].splitlines()[0]
        r=Ball(ball(A.split(' lo=')[1].split(' hi=')[0]).lo,ball(A.split(' hi=')[1]).hi)
        assert r.inside('-1.35e-12','-1.6e-13') if k==F('.5') else r.inside('5.91e-12','7.10e-12')
        values[p,k]=r
        print('TIE',p,t.split()[1],r.show(16))
    for k in (F('.5'),F('1.5')):assert values[256,k].overlap(values[512,k])
    assert F('.949211779506')-F('.9492117795055')==F('5e-13')==F('.9492117795065')-F('.949211779506')

def replay(h):
    s=read('monoreplay-'+h+'.log')
    assert s.startswith(h) and s.count('PASS_MONO ')==2 and 'FAIL' not in s
    if h!='darwin': assert 'virtual_limit_KiB=700000' in s and int(s.split('maxrss_kib=')[1])<700000
    else: assert 'Darwin arm64' in s and 'workers=1' in s
    for b in (256,512):
        assert s.count(f'BERN {b} ')==6
        boxes=re.findall(rf'^BERN {b} (-?\d+) (\[[^]]+\]) (\[[^]]+\])$',s,re.M)
        assert [int(j) for j,p,q in boxes]==list(range(-45,45,15))
        for _,p,q in boxes:
            assert F('.90')<ball(p).lo<ball(q).hi<F('1.30')
        line=s.split(f'ANALYTIC {b} sup=')[1].splitlines()[0]
        assert ball(line.split(' remainder=')[0]).inside(0,M)
        assert ball(line.split(' remainder=')[1].split(' high=')[0]).inside(0,'.00121')
        assert ball(line.split(' high=')[1].split(' high_d=')[0]).inside(0,'1e-14')
        assert ball(line.split(' high_d=')[1]).inside(0,'1e-6')
        line=s.split(f'PASS_MONO {b} ')[1].splitlines()[0]
        c=Ball(ball(line.split('opt_lo=')[1].split(' opt_hi=')[0]).lo,ball(line.split(' opt_hi=')[1].split(' raw_lo=')[0]).hi)
        assert c.inside('.90','1.30')
        assert c.lo<min(ball(p).lo for _,p,q in boxes)
        assert c.hi>max(ball(q).hi for _,p,q in boxes)
        r=Ball(ball(line.split('raw_lo=')[1].split(' raw_hi=')[0]).lo,ball(line.split('raw_hi=')[1]).hi)
        assert r.inside('7.06','7.47')
        assert abs(r.lo-c.lo-F('6.163'))<F('1e-7')
        assert abs(r.hi-c.hi-F('6.164'))<F('1e-7')
        print(h,b,'Arb derivative of difference',r.show(7))

if __name__=='__main__':
    assert __debug__
    left=read('nodes-left-linux-A.log')
    right=read('nodes-right-linux-A.log')
    for t in [left,right]:
        assert t.count('BEGIN ')==12 and t.count('FINAL ')==12
        assert 'Linux x86_64 virtual_limit_KiB=1800000' in t and 0<int(t.split('maxrss_kib=')[1])<1800000
    from nodedata import block
    generated=list(block())
    got=(root/'src/monoreplay.cpp').read_text().split('NodeInput nodes[]={')[1].split('};')[0].strip('\n').splitlines()
    assert got==generated
    ties()
    results=[]
    for h in ('linux-A','linux-B','darwin'):
        replay(h)
        g=read('guard-'+h+'.log')
        assert g.startswith(h) and 'FAIL' not in g and g.count('PASS_GUARD ')==2
        if h!='darwin': assert 'virtual_limit_KiB=700000' in g and int(g.split('maxrss_kib=')[1])<700000
        else: assert 'Darwin arm64' in g and 'workers=4' in g
        for b in (256,512):
            section=g.split(f'BEGIN_GUARD {b}\n')[1].split(f'PASS_GUARD {b}\n')[0]
            assert section.count('errors 0')==3 and section.count('BAND ')==3
            for j,n in enumerate((270,432,108),1):
                row=section.split(f'BAND {j} positive ')[1].splitlines()[0].split()
                assert int(row[4])==n and int(row[6])==2*int(row[8])-n
                assert int(row[0])+int(row[2])==int(row[8])
            assert ball(section.split('SMALL ')[1].splitlines()[0]).lo>F('.79')
            assert ball(section.split('DEN ')[1].splitlines()[0]).lo>F('1.12')
            for m in (2,-2):
                for i in (0,1):assert ball(section.split(f'TRACE {m} {i} ')[1].splitlines()[0]).hi<(F('-5.56') if i else F('18.13'))
            print('ENDPOINTS',h,'+ 12 auxiliary points from linux-A')
            results.append(check([left,right,read('fine-'+h+'.log')],b))
    extra=read('nodes-right-linux-B-256.log')
    assert extra.startswith('linux-B\n') and extra.count('FINAL 256 ')==6 and 'BEGIN 512 ' not in extra
    print('ADDITIONAL RUN with six positive-offset auxiliary nodes from linux-B at 256 bits')
    results.append(check([left,extra,read('fine-linux-B.log')],256))
    for k in xs:
        assert max(p[k].lo for p,f in results)<=min(p[k].hi for p,f in results)
    print('PASS strict monotonicity under the uniform analytic bounds')
