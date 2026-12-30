"""Directed comparisons for numbers reported in the paper. All comparisons use rationals."""
from controls import Q, Path, readball, powers, math, Counter
import json
from packets import memory
from finite import states
from starcheck import series

def exponential(x):
    assert 0<x<1
    return sum(x**i/math.factorial(i) for i in range(10))+x**10/math.factorial(10)/(1-x/11)

def outward(observed,printed,scale=1):
    bounds=printed.split()
    assert len(observed)==len(bounds)
    for v,z in zip(observed,bounds):
        step=Q(1,10**len(z.split('.')[1]))
        assert Q(z)-step<Q(v)/scale<Q(z),(v,z)

def normalization():
    log=Path('logs/bridge256.log').read_text().splitlines()
    def entry(prefix):
        line,=[v for v in log if v.startswith(prefix+' ')]
        return line.split()
    for n,B,r,lo,hi,rate,inner,L in [
        (3,2000,10005,'0.12862778','0.12862779','0.00049987504','0.59989',80019999),
        (2,1362,10002,'0.31689765','0.31689766','0.00019998000','0.20810',200020000)]:
        a,e=powers(n,Q(B,1000),85)
        left,right=readball(entry('rep %d 1 0'%n)[-1])
        assert Q(lo)<left<=right<Q(hi)
        assert Q(lo)<a[1,0]/(n*(a[0,0]+e))<(a[1,0]+e)/(n*a[0,0])<Q(hi)
        left,right=readball(entry('interval %d %d %d'%(n,B,r))[-1])
        assert Q(rate)<left<=right<Q(rate)+Q(1,10**11)
        assert (L-1)*right<40000<L*left
        assert Q(inner)<readball(entry('floor %d 1000'%n)[-2])[0]
    assert readball(entry('floor 2 1362')[-1])[0]>Q('.004815')
    assert readball(entry('ceiling 2 1362')[-1])[1]<Q('.432160')
    for b,x,y in zip([250,500,750,1000,1250,1362],[7602676,11248867,12476716,11404496,7112109,481515],
                     [10688208,19131797,26701644,33719046,40345777,43215978],strict=True):
        assert math.floor(readball(entry('floor 2 '+str(b))[-1])[0]*10**8)==x
        assert math.ceil(readball(entry('ceiling 2 '+str(b))[-1])[1]*10**8)==y
    a,b=readball(entry('value KKN2')[-1])
    assert Q('.345485')<a<b<Q('.345495')
    assert Q('.0295')<a/Q('.3353')-1<b/Q('.3353')-1<Q('.0305')
    assert Q(9,32)==Q(9,16)/2 and Q(9,16)==Q('.5625')
    assert Q('.4687')<9/(2*Q('9.599991'))<Q('.4688')
    assert Q('2.4')*3/4==Q('1.8')

def three(s):
    U=10**14
    assert (s['count'],s['improved'],s['scale'])==(6505,6489,U)
    outward(list(map(Q,s['tail'])),'0.987075 0.968279 0.986139 0.958546 0.964686 0.562541')
    outward(s['pairs'],'0.016095 0.004306 0.001303 0.042407 0.006297 0.002492 0.071455 0.009421 0.005086',U)
    for key,limits in [('unrestricted','0.04511677 0.02577424 0.01135282'),('surviving','0.03390246 0.02016708 0.00574567')]:
        v=s[key]
        assert len(v)==16
        totals=[sum(v),max(sum(y for j,y in enumerate(v) if j>>i&1) for i in range(4)),
                max(sum(y for j,y in enumerate(v) if not j&k) for k in range(16) if k.bit_count()==2)]
        outward(totals,limits,U**2)
    V=dict(zip(states(18),json.loads(Path('logs/witness.json').read_text()),strict=True))
    assert V[2,0,0,0,0]==7879479089529 and Q('.727')**2==Q('.528529')
    assert V[0,0,1,0,1]==1621210943827 and V[0,0,1,1,4]==414080050040
    assert Q('.012')+exponential(Q('.078'))-1<Q('.095')
    assert Q('.0059')+Q('.082')/4+Q('.052')/2==Q('.0524')
    assert Q('1.0005')*exponential(Q('.0524'))<Q('1.055')

def two(s):
    b,c,A=memory()
    f=Q('.987')
    assert (b[49],b[50],c,A)==(Q('.511850443308'),Q('.504166527014'),Q('.98498797'),Q(511850443308,258644136484))
    block=sum(b[i]*f**i for i in range(2,51,2))/(1-b[50]*f**50)
    assert block<Q('18.867')<A*(f*c)**2/(1-(f*c)**2)
    P,V,T,M,M5,X,D,T2=map(Q,s['loads'])
    assert P<Q('.03618233')<Q('.036183')<Q('.03619')
    assert V<Q('.01301929')<Q('.01302')
    assert T<Q('.418217') and T2<Q('.017614') and D<Q('.03105')
    assert M<Q('.061048') and M5<Q('.009791') and X<Q('.00012405')
    p,h,a=map(Q,['.03619','.02911','.00451'])
    assert Q('.3169')*Q('1.0002')*exponential((p+h)/2+a)<Q('.328964')<Q('.329')
    xi=(Q('.328964')/Q('.329'))**6
    assert Q('.03618233')*xi<Q('.036159')<(1-Q('.00068'))*p
    assert Q('.01301929')*xi<Q('.013011')<(1-Q('.00068'))*Q('.01302')
    assert Q('.01302')*exponential(p)/3<a
    assert Q('.03105')<h*(1+p+h+(p+h)**2/2)
    assert Q('1.362')/4<Q('.3169')*Q('1.09')

def grids():
    rows=Path('logs/rectangles256.log').read_text().splitlines()[:-1]
    small=Path('logs/slab256.log').read_text().splitlines()[:-1]
    nodal=[]
    for row in small:
        a,c,d=[readball(t)[1] for t in row.split()[-4:-1]]
        nodal.append(math.ceil((max(a,d)+c)*10**8))
    assert nodal==[339466,12938,52036,5664,278,432711,17416,75941,9916,551]
    assert [math.ceil(readball(row.split()[-1])[1]*10**6) for row in rows]==[
        246047,349502,1299451,2380152,2495837,780379,1720213,3203969,3498029,3499996]
    for w,r,eps in [('2','0.983758','0.00332782'),('3','0.999813','0.00000265724')]:
        a,b=[row.split() for row in rows if row.split()[1]==w][-2:]
        assert a[3]=='6' and b[3]=='8'
        assert readball(a[10])[1]<Q(r)<readball(b[12])[0]
        assert 1-readball(b[13])[1]>Q(eps)
    # Avoid evaluating logarithms. Compare powers of the star ratio R by degree.
    for w,lower,loss in [(4,163*10**15,Q(1,10**16)),(6,289*10**36,Q(6,10**38))]:
        degrees=Counter(2+int(0<i<w)+int(0<j<w) for i in range(w+1)
                        for j in range(w+1) if (i+j)%2==0)
        assert [degrees[d] for d in (2,3,4)]==([4,4,5] if w==4 else [4,8,13])
        m=math.lcm(4,5,8,11)
        # Compare each factor separately to a decimal lower bound, then multiply.
        product=Q(1)
        for d,count in degrees.items():
            u=series(d,4,Q(16))[0]
            l=series(1,1,Q(8*(3*d-1)))[1]
            y=u**(m//4)/l**(m*(2*d)//(3*d-1))
            a,b=0,10**12
            while b-a>1:
                k=(a+b)//2
                if Q(k,10**7)**m<y:a=k
                else:b=k
            product*=Q(a,10**7)**count
        assert product>lower and Q(16,lower+1)<loss
    # The mesh program itself asserts the strict band test using Arb balls.
    # This separate check covers rounding of its nearest-decimal diagnostics.
    lines=Path('logs/mesh256.log').read_text().splitlines()[:-1]
    assert len(lines)==8
    for i,(l,v) in enumerate(zip(lines,'9.060e-6 5.710e-7 2.092e-8 3.112e-10 9.718e-6 1.767e-6 3.197e-7 7.139e-8'.split())):
        n,k=divmod(i,4)
        assert l.startswith(f'mesh faces {n+1} k {k+1} cells {100 if k==0 else 10} ')
        assert Q(l.split()[-1])<Q(v)<Q('.00001')

if __name__=='__main__':
    assert __debug__
    data=json.loads(Path('logs/results.json').read_text())
    normalization()
    three(data['SU3'])
    two(data['SU2'])
    grids()
    print('Printed interval, table, margin and fixed-grid comparisons OK')
