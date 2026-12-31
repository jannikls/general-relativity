"""Recombine outward printed intervals using exact rational endpoints. Run with python3 -B."""
from fractions import Fraction as F
import re, pathlib
from dataclasses import dataclass
root=pathlib.Path(__file__).resolve().parents[1]
def read(n):
    return (root/'logs'/n).read_text()
@dataclass(frozen=True)
class Ball:
    lo:F
    hi:F
    def __add__(x,y):return Ball(x.lo+y.lo,x.hi+y.hi)
    def __sub__(x,y):return Ball(x.lo-y.hi,x.hi-y.lo)
    def inside(x,a,b):return F(a)<x.lo<=x.hi<F(b)
    def overlap(x,y):return max(x.lo,y.lo)<=min(x.hi,y.hi)
    def show(x,n=10):
        d=10**n
        def fmt(m):return ('-' if m<0 else '')+str(abs(m)//d)+'.'+str(abs(m)%d).zfill(n)
        return '['+fmt(x.lo*d//1)+', '+fmt(-(-x.hi*d//1))+']'
def ball(s):
    f=s.strip('[] \n').split('+/-')
    m=F(f[0].strip() or 0)
    r=F(f[1].strip()) if len(f)==2 else F(0)
    assert r>=0
    return Ball(m-r,m+r)
def check_panels(t):
    # Check consistency at the resolution printed, including the mode labels.
    # Row 24 is implicit in the initial radius, not individually printed here.
    budget=ball(t.split('initial=')[1].splitlines()[0])
    tail=F(0)
    modes={}
    for l,m,start,low,high in re.findall(
            r'^TAIL (\d+) (-?2) from=(.*?) low=(.*?) high=(.*)$',t,re.M):
        l,m=int(l),int(m)
        w=F(14 if m<0 else 36 if l<5 else 31 if l<7 else 26 if l<9 else 21,10)
        v,c,h=map(ball,(start,low,high))
        assert h.lo>0 and v.lo>=0 and v.lo<=w
        assert (v==c==ball('0')) or (v.lo>0 and c.lo>0)
        tail+=c.lo+h.lo
        assert (m,l) not in modes
        modes[m,l]=[v,ball(str(w))]
    assert len(modes)==44 and tail<=min(-budget.lo,budget.hi)
    rows=sorted((int(x.split()[1]),x) for x in t.splitlines() if x.startswith('CELL '))
    assert [i for i,x in rows]==list(range(259))
    previous=(-2,0)
    for i,x in rows:
        rec=re.fullmatch(r'CELL \d+ (-?2) (\d+) (\[[^]]+\]|0) (\[[^]]+\]|0) (\d+) (\d+) value=(.*?) rad=(.*)',x)
        assert rec,x
        m,l,left,right,an,gn,value,radius=rec.groups()
        m,l=int(m),int(l)
        assert (m,l) in modes and previous<=(-m,l)
        previous=(-m,l)
        v,w=modes[m,l]
        p,q,z,r=map(ball,(left,right,value,radius))
        assert v.overlap(p) and p.hi<q.lo and q.lo<=w.hi
        assert int(gn)>=6 and (m==2 or int(an)==0)
        assert 0<r.lo<=(z.hi-z.lo)/2
        modes[m,l][0]=q
    assert all(v.overlap(w) for v,w in modes.values())

def check_soft(section):
    rows=re.findall(r'^  l=\d+ gamma=(.*?) gEv=(.*)$',section,re.M)
    assert len(rows)==19
    assert all(ball(g).hi>0 and ball(g).lo<=1 for g,v in rows)
    total=sum((ball(v) for g,v in rows),ball('0'))
    assert total.overlap(ball(section.split('  sum=')[1].split(' tail<=')[0]))
    assert ball(section.split(' S=')[1].splitlines()[0]).overlap(
        ball(section.split('PASS ')[1].split(' ',2)[2].splitlines()[0]))

def check_mode(lines,b,modes):
    seen=set()
    z=ball('0')
    for line in lines:
        if not line.startswith(f'MODE {b} '):continue
        l,m=map(int,line.split()[2:4])
        if m not in modes:continue
        assert (l,m) not in seen and 'FAIL' not in line
        seen.add((l,m))
        v=ball(line.split(' value=')[1])
        hi=ball(line.split(' high=')[1].split(' from=')[0].split(' value=')[0])
        assert hi.lo>0
        if l==24:
            far=ball(line.split(' inf=')[1].split(' W=')[0])
            assert far.lo>0 and far.lo+hi.lo<=min(-v.lo,v.hi)
        else:
            c=ball(line.split(' vertical=')[1].split(' ext=')[0].split(' main=')[0])
            assert c.lo>=0 and (c.lo>0 or ' from=0 vertical=0 ' in line)
            assert c.lo+hi.lo<=(v.hi-v.lo)/2
        z+=v
    assert seen=={(l,m) for m in modes for l in range(2,25)}
    return z
def coarse(host):
    data=read('spins-'+host+'.log')
    first=read('integral-800-'+host+'.log')
    soft=read('soft-'+host+'.log')
    assert all('FAIL' not in d and 'INCOMPLETE' not in d for d in [data,first,soft])
    assert 'spin=800 workers=' in first
    bounds = {800:('-1.282','-1.280'),900:('-.349','-.346'),940:('-.066','-.064'),
              949:('-.00180','-.00066'),950:('.00547','.00637'),960:('.082','.084'),990:('.574','.587')}
    assert len(soft.split('spin='))==15
    for section in soft.split('spin=')[1:]:
        check_soft(section)
        h=section.splitlines()[0]
        assert [int(l) for l in re.findall(r'^  l=(\d+) ',section,re.M)]==list(range(2,21))
        assert 'PASS '+h.split('bits=')[1]+' '+h.split('/')[0]+' ' in section
        assert ball(section.split('tail<=')[1].split(' S=')[0]).inside('0','3e-17')
    result={}
    for b in [256,512]:
        for s in [800,900,940,949,950,960,990]:
            L=re.findall('PASS '+str(b)+' '+str(s)+' (.*)',soft)
            assert len(L)==1
            S=ball(L[0])
            assert S.hi-S.lo<F('2e-15')
            assert data.count('spin='+str(s)+' workers=')==1
            seg=data.split('spin='+str(s)+' workers=')[1].split('FLINT')[0]
            msum=check_mode(seg.splitlines(),b,[-2] if s==800 else [-2,2])
            label=('NEGATIVE_M' if s==800 else 'TOTAL')+f' {b} {s} '
            only=[l for l in seg.splitlines() if l.startswith(label)]
            assert len(only)==1
            opt=ball(only[0].split(label)[1])
            assert opt.overlap(msum)
            if s==800:
                opt+=check_mode(first.splitlines(),b,[2])
                assert opt.inside('.5114','.5122') and S.inside('1.792755578459745','1.792755578459746')
            raw=opt-S
            assert raw.inside(*bounds[s])
            print(host,b,s,'Copt',opt.show(),'S',S.show(15),'Craw',raw.show())
            result[b,s]=(opt,S,raw)
    return result
def fine(host):
    txt=read('fine-'+host+'.log')
    result={}
    for segment in txt.split('BEGIN ')[1:]:
        assert 'FAIL' not in segment and 'INCOMPLETE' not in segment
        check_panels(segment)
        b,a=segment.splitlines()[0].split()
        assert (int(b),a) not in result
        tails=re.findall(r'^TAIL (\d+) (-?2) ',segment,re.M)
        assert tails==[(str(l),str(m)) for m in (2,-2) for l in range(2,24)]
        n=int(segment.split('PLAN ')[1].split()[0])
        assert n==259 and segment.count('FINAL ')==1
        cells=set()
        v=ball(segment.split('initial=')[1].splitlines()[0])
        assert v.inside('-3.59e-13','3.59e-13') and v.lo<0<v.hi
        for line in segment.splitlines():
            if line.startswith('CELL '):
                i=int(line.split()[1])
                assert i not in cells
                cells.add(i)
                v+=ball(line.split('value=')[1].split(' rad=')[0])
        assert cells==set(range(n))
        S=ball(segment.splitlines()[1].removeprefix('S '))
        t=segment.split('FINAL ')[1].splitlines()[0]
        assert t.split()[0]==b and ball(t.split(' ',1)[1].split(' opt=')[0]).lo<=F(a)<=ball(t.split(' ',1)[1].split(' opt=')[0]).hi
        opt=ball(t.split(' opt=')[1].split(' raw=')[0])
        raw=ball(t.split(' raw=')[1].split(' lo=')[0])
        tight=Ball(ball(t.split(' lo=')[1].split(' hi=')[0]).lo,ball(t.split(' hi=')[1]).hi)
        assert v.overlap(opt) and raw.overlap(v-S) and (opt-S).overlap(tight) and tight.overlap(raw)
        assert tight.lo<=tight.hi and tight.overlap(v-S)
        if a.endswith('46'):
            assert tight.inside('-3.3195e-10','-3.3076e-10')
            assert opt.inside('.38192636891230','.38192636891370')
            assert S.inside('.381926369244252','.381926369244254')
            assert (opt-S).hi<F('-3.2e-10')
        else:
            assert tight.inside('3.2198e-10','3.2317e-10')
            assert opt.inside('.38192636901132','.38192636901268')
            assert S.inside('.381926368689509','.381926368689510')
            assert (opt-S).lo>F('3.1e-10')
        result[int(b),a]=(opt,S,tight)
        print(host,b,a,'Copt',opt.show(14),'S',S.show(15),'Craw',tight.show(14))
    assert set(result)=={(b,a) for b in [256,512] for a in ('0.94921177946','0.94921177955')}
    for b in [256,512]:
        L,U='0.94921177946','0.94921177955'
        width=F(U)-F(L)
        assert width==F('9e-11')
        for j,lo,hi in [(0,'1.08','1.12'),(2,'7.25','7.29')]:
            delta=result[b,U][j]-result[b,L][j]
            assert delta.inside(F(lo)*width,F(hi)*width)
    return result
def slope(host):
    log=read('slope-'+host+'.log')
    assert 'FAIL' not in log and log.count('SOFT_D ')==2
    tails=re.findall('^DERIV_TAIL (.*)',log,re.M)
    assert len(tails)==2
    result={}
    for b,t in zip([256,512],tails):
        tail=ball(t)
        assert tail.inside(0,'9.76e-13')
        rows=re.findall(r'^DERIV '+str(b)+r' (\d+) (.*)',log,re.M)
        assert sorted(int(l) for l,v in rows)==list(range(2,21))
        s=sum([ball(v) for l,v in rows],Ball(-tail.hi,tail.hi))
        v=ball(log.split(f'SOFT_D {b} ')[1].splitlines()[0])
        assert v.overlap(s) and v.inside('-6.164','-6.163') and s.inside('-6.164','-6.163')
        print(host,b,'soft derivative',v.show(9))
        result[b,'soft derivative']=(v,)
    return result
def formal():
    lean=read('lean.log')
    assert 'sorryAx' not in lean and 'already been declared' not in lean
    source=(root/'lean/Screen.lean').read_text()
    assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',source)
    names=re.findall(r'^theorem (\w+)',source,re.M)
    assert len(names)==64 and f'PASS {len(names)} theorems' in lean
    assert lean.count('Lean (version 4.37.1,')==2
    for name in names:
        assert "'KerrScreen."+name+"' depends on axioms: [propext, Classical.choice, Quot.sound]" in lean
    mutants=re.findall(r'^REJECT (\w+) (\d+) (\d+)',lean,re.M)
    errors=[int(i) for i in re.findall(r'<stdin>:(\d+):\d+: error',lean)]
    assert len(set(m for m,_,_ in mutants))==24 and 'PASS 24 mutants' in lean
    assert all(any(int(lo)<=e<=int(hi) for e in errors) for _,lo,hi in mutants)
    assert all(any(int(lo)<=e<=int(hi) for _,lo,hi in mutants) for e in errors)
    sym=read('symbolic.log').splitlines()
    assert len(sym)==29 and all(s.startswith('PASS ') for s in sym)
    print('PASS Lean',len(names),'theorems,',len(mutants),'mutants,',len(sym),'symbolic checks')
def machinery(host):
    for n in ('integral-800','spins','fine','soft','slope'):
        t=read(n+'-'+host+'.log')
        assert t.startswith(host) and 'FLINT ' in t and 'INCOMPLETE' not in t and 'FAIL' not in t
        if host=='darwin':
            assert 'Darwin arm64' in t and all(1<=int(x)<=4 for x in re.findall('workers=(\\d+)',t))
        else:
            assert 'Linux x86_64 virtual_limit_KiB=1800000' in t
            mem=re.findall(r'^maxrss_kib=(\d+)',t,re.M)
            assert len(mem)==1 and 0<int(mem[0])<1800000
            print(host,n,'maxrss_kib',mem[0])
if __name__=='__main__':
    assert __debug__
    formal()
    for host in ('linux-A','linux-B','darwin'):machinery(host)
    for proc in (coarse,fine,slope):
        tables=[proc(h) for h in ('linux-A','linux-B','darwin')]
        for (_,s),row in tables[0].items():
            for j in range(len(row)):
                xs=[t[b,s][j] for t in tables for b in [256,512]]
                assert max(x.lo for x in xs)<=min(x.hi for x in xs)
    print('PASS all six runs overlap on each reported quantity')
