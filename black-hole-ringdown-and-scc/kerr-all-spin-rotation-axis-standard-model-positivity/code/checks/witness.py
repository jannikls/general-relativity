"""Per-row rational assembly with a uniform two-parts-in-10^15 thermal allowance.
Run on a remote archive copy. Prints CSV to stdout and diagnostics to stderr."""
from pathlib import Path
from fractions import Fraction as Q
import sys, math, csv, bisect
if not __debug__: raise SystemExit("use ordinary Python")
# atan(1/2)+atan(1/3)=pi/4, positive final term for an upper bound
upper=Q('3.141592653589794')
assert 4*sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(31) for k in (2,3))<upper
assert sum(Q(1,math.factorial(i)) for i in range(6))>Q(27,10)
assert Q(27,10)**35>10**15
def load(d,name): return [r.split() for r in (d/(name+'.txt')).read_text().splitlines()]
dirs=[Path('logs')/h/b for h in ('arm','linuxA','linuxB') for b in ('256','512')]
for n in ('ang0','angx0','jobs','negative','credit','charges'):
    assert all((d/(n+'.txt')).read_bytes()==(dirs[0]/(n+'.txt')).read_bytes() for d in dirs)
ang=[list(map(Q,r[:5])) for n in ('ang0','angx0') for r in load(dirs[0],n)]
ang.append([Q(40),math.inf,Q('4.9907'),Q('5.0512'),Q('.9603')])
assert len(ang)==748 and all(u[1]==v[0] for u,v in zip(ang,ang[1:]))
cuts=[x[0] for x in ang]
rad=[load(d,'gain') for d in dirs]
assert all(len(tab)==10010 for tab in rad)
credit=load(dirs[0],'credit')
jobs=load(dirs[0],'jobs')
rows=list(csv.reader(open('data/cover.csv')))[1:]
assert len(credit)==len(rows)==65
writer=csv.writer(sys.stdout,lineterminator='\n')
writer.writerow(['i','left','right','paid','radius_fail','other_zero','credit_nano','gravity_cost_nano','photon_cost_nano','weyl_cost_nano','C1_nano','C3_nano','C5_nano']+[f'{d.parent.name}_{d.name}_spare_1e-18' for d in dirs]+['mixed_spare_1e-18'])
minima=[];max_abs=0;least=None
for i,r in enumerate(rows):
    a=Q(i,200);b=min(Q(i+1,200),Q(12,37))
    y,g1,g2,p1,p2,w1,w2,c0,c1,c3,c5=map(int,r[3:])
    assert (Q(r[1]),Q(r[2]))==(a,b)
    # Truncate the lower prefactor to 18 digits after the decimal point.
    f2=(1+a*a)**3/(1-a*a)/(4*upper**4)
    factor=Q(math.isqrt(math.floor(10**36*f2)),10**18)
    totals=[Q(0)]*7;cnt=0;fail=0
    x=Q(8,25)
    for j in range(154):
        k=154*i+j;v=x+Q(1,100 if j<118 else 50)
        rec=list(map(int,jobs[k]))
        assert [Q(rec[m],rec[m+1]) for m in (0,2,4,6)]==[a,b,x,v]
        assert Q('3.14')*(4*x/b**2-2*b*Q(37,35))>35
        assert Q(37,35)*max(2*b,2*v*Q(37,72))<3
        group=ang[bisect.bisect_right(cuts,x/b)-1:bisect.bisect_right(cuts,v/a if a else math.inf)]
        g=Q(math.floor(10**9*min(t[4] for t in group))-1,10**9)
        assert g>0
        if rad[0][k][0]=='fail':
            assert all(tab[k]==['fail','radius'] for tab in rad)
            fail+=1
        else:
            raw=[Q(tab[k][0]) for tab in rad]
            max_abs=max(max_abs,max(map(abs,raw)))
            values=[]
            for z in raw:
                # Slacken the 17-digit conversion, then round the gain down independently.
                D=z-abs(z)*Q(1,10**15)
                B=max(0,D-Q(2,10**15)*(D+2))
                values.append(Q(math.floor(10**18*B),10**18))
            assert all(q>0 for q in values) or all(q==0 for q in values)
            if min(values)>0:
                cnt+=1
                least=min(min(raw),least) if least is not None else min(raw)
            for m,f in enumerate(values+[min(values)]):
                totals[m]+=x*(v-x)*g*f
        x=v
    assert x==Q('2.22')
    assert list(map(Q,credit[i]))==[i,a,b,cnt,y,y]
    spare=[math.floor(factor*t*10**18)-10**9*y for t in totals]
    assert min(spare[:6])>=0
    minima.append(spare)
    assert c0==y-g1-g2-p1-p2 and [c1,c3,c5]==[c0-j*(w1+w2) for j in (1,3,5)]
    writer.writerow([i,a,b,cnt,fail,154-fail-cnt,y,g1+g2,p1+p2,w1+w2,c1,c3,c5,*spare])
for name,values in zip(dirs+['pointwise mixed'],zip(*minima)):
    print(name,'minimum spare in 1e-18 and row',min((v,i) for i,v in enumerate(values)),file=sys.stderr)
assert least>Q('1e-10')
print('least positive raw',least,'maximum modulus of printed lower D',max_abs,file=sys.stderr)
print('WITNESS_OK',file=sys.stderr)
