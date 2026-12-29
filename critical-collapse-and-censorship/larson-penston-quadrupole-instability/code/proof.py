"""Exact rational replay of the certificates returned by the remote executables."""
from dataclasses import dataclass
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import re
from grid import grid

def check(test,msg):
    if not test:raise ValueError(msg)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def ball(s):
    m=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s)
    check(m is not None,'ball syntax')
    a,b,p=map(int,m.groups())
    check(a<=b,'endpoints')
    return Q(a,10**p),Q(b,10**p)

def receipt(kind):
    raw=Path(kind+'.release').read_bytes()
    check(raw==Path(kind+'.sanitize').read_bytes(),'different output')
    d=json.loads(Path(kind+'.json').read_text())
    check(d['flags']==['-std=c++20','-Wall','-Wextra','-Werror','-pthread','-no-pie','-fno-fast-math','-ffp-contract=off'],'standards')
    check(d['options']==[['-O2'],['-O1','-fsanitize=address,undefined','-ftrapv','-fno-sanitize-recover=all','-fno-omit-frame-pointer']],'builds')
    sources=['arb_core.hpp','core.hpp',kind+'.cpp']
    if kind in ('spectrum','small'):sources+=['wave.hpp','visibility.release','grid.txt' if kind=='spectrum' else 'far.hpp']
    check(d['sources']=={p:digest(Path(p).read_bytes()) for p in sources},'source drift')
    ids={'visibility':range(-1,20),'spectrum':range(84),'small':range(-1,14),'anchor':[0]}[kind]
    lines=raw.splitlines(keepends=True)
    check([i for job in d['jobs'] for i in job['ids']]==list(ids),'incomplete job set')
    start=0
    for job in d['jobs']:
        check(job['arch']=='x86_64' and job['flint'].startswith('3.0.1'),'platform')
        n=sum(4 if kind=='anchor' else 17 if kind=='small' and i==-1 else 1 for i in job['ids'])
        buf=b''.join(lines[start:start+n])
        check(job['sha256']==[digest(buf)]*2,'job bytes')
        start+=n
    check(start==len(lines) and raw.endswith(b'\n'),'trailing output')
    print('PASS',kind,len(d['jobs']),'paired jobs',digest(raw))
    return raw.decode('ascii').splitlines()

NS=Q('0.010485125355808154923292571600749963167234116615537801365')
D=Q('1e-41')
NEWTON=Q('0.35215633033616426953531')
def visibility(lines,anchor):
    v=lines[0].split()
    check(v[0]=='fold' and len(v)==9,'fold record')
    qp,tp,w,V,d,dw,n0,sonic=map(ball,v[1:])
    tau=Q('0.636488849576877861200966082699932011143374687876622725080775')
    check(qp[0]<=NS<=qp[1] and tp[0]<=tau<=tp[1] and Q('.62')<tau<Q('.64'),'fold point')
    check(w[1]<0 and (-w[0]-Q('3e-42'))**2<NS<(-w[1]+Q('3e-42'))**2,'null residual')
    check(max(map(abs,dw))<=Q('1e-41') and Q(8)<d[0] and V[0]>-7,'fold fields')
    # The enclosed minimum differs from w(tau) by at most dw^2/2.
    residual=Q('3e-42')+Q('1e-82')/2
    check(Q('.01')<NS-D<NS+D<Q('.0106') and 4*Q('.0106')*16<1,'slope')
    check(residual/7+Q(3,7)*D<D,'scalar Krawczyk')
    check((NS-D)*10**6>10335+530*Q(26,100),'trapped coverage')
    check(w[1]<-Q('1e-42') and (-w[0]-Q('1e-42'))**2<NS<(-w[1]+Q('1e-42'))**2,'tight null residual')
    rounded=Q('0.010485125355808154923292571600749963167234')
    check((Q('1e-42')+Q('5e-83'))/4<Q('3e-43') and abs(NS-rounded)+Q('3e-43')<Q('5e-43'),'41 significant digits')
    check((-w[0]-Q('1e-43'))**2<NS,'one-sided residual')
    lower=NS-Q('1e-42')/4
    upper=NS+(Q('1e-43')+Q('5e-83'))/4
    check(rounded-Q('3e-43')<lower<upper<rounded+Q('3e-43'),'printed centre error')
    check(w==(-Q(102396901104516609894125847895480147808391,10**42),
              -Q(102396901104516609894125847895480147808390,10**42)),'printed w endpoints')
    check(min(tau-Q('.60'),Q('.68')-tau)-D>Q('.03') and Q('.03')**2/2-8*D>Q('1e-4'),'interior gap')
    print('PASS 41 significant digits and radius < 3e-43 about', '0.010485125355808154923292571600749963167234')
    models=[]
    check(len(lines)==21 and len(anchor)==4,'records')
    for i,line in enumerate(lines[1:]):
        p=line.split()
        check(p[:7]==['pressure',str(i),str(530*i),str(530*(i+1)),'regular','convex','dq'] and len(p)==33,'pressure')
        models.append([list(map(ball,p[j:j+13])) for j in (7,20)])
    def evaluate(i,x):
        t=(x*10**6-265-530*i)/530
        check(abs(t)<=1,'pressure disk')
        def val(c):
            z=sum((a+b)*t**k/2 for k,(a,b) in enumerate(c[:-1]))
            rad=sum((b-a)*abs(t)**k/2 for k,(a,b) in enumerate(c[:-1]))+c[-1][1]
            check(rad<Q('2e-16'),'model size')
            return z-rad,z+rad
        return list(map(val,models[i]))
    def join(v1,v2):
        for (a,b),(c,d) in zip(v1,v2):
            check(max(a,c)<=min(b,d) and max(b,d)-min(a,c)<Q('1e-15'),'shooting overlap')
    for i in range(1,20):
        x=Q(530*i,10**6)
        join(evaluate(i-1,x),evaluate(i,x))
    join(evaluate(19,NS),[n0,sonic])
    tr=[ball(line.split()[1]) for line in anchor[:2]]
    join(evaluate(0,Q(0)),tr)
    for (a,b),m in zip(tr,[29974483148154816,-13411172805800462]):
        check(m<=a*10**16<=b*10**16<=m+1,'isothermal anchor')
    for line,sign in zip(anchor[2:],[-1,1]):
        tag,j,x,b=line.split()
        check(tag=='newton' and int(j)==sign and min(sign*t for t in ball(x))>ball(b)[1]>=0,'Newton sign')
    print('PASS 20 shooting disks, 19 joins, isothermal anchor, fold join, Krawczyk contraction, Newton bracket')

@dataclass
class Panel:
    lo:int
    hi:int
    mid:int
    S:int
    slope:Q
    R:int
    pct:int
    delta:Q
    def centre(self,x):return self.S+(x-self.mid)*self.slope
    @property
    def error(self):return Q(self.R*self.pct,100)
    def enclosure(self,x):
        z=self.centre(x)
        return (z-self.error)/10**9,(z+self.error)/10**9

def panels(small,near):
    check(len(small)==31 and len(near)==84,'panel inventory')
    for i,line in enumerate(small[:15]):
        tag,k,v=line.split()
        check(tag=='inequality' and int(k)==i and ball(v)[1]<0,'cone')
    check(small[15]=='barrier 32 64 complex sensitivity' and small[16].startswith('identity ') and ball(small[16].split()[1])[1]<0,'GHJ')
    check(ball(small[16].split()[1])==(-Q('1.397396'),-Q('1.047600')),'Jacobian column convention')
    out=[]
    for i,line in enumerate(small[17:]):
        tag,*items=line.split()
        j,lo,hi,pct,w,ds,drive=map(int,items)
        check(tag=='small' and (i*10000,i*10000+10000,i,1)==(lo,hi,j,w) and ds>0 and drive>0,'far panel')
        out.append(Panel(lo,hi,0,352156330,Q('5.92'),90000,pct,Q(drive,ds)))
    gridlines=list(grid())
    check(gridlines==Path('grid.txt').read_text().splitlines() and len(near)==len(gridlines),'predictors')
    for i,line in enumerate(near):
        tag,*items=line.split()
        j,idx,lo,hi,m,h,S,H,R,end,pct,w=map(int,items)
        check(tag=='panel' and ' '.join(items[1:-2])==gridlines[i] and (j,w)==(i,1),'record')
        check((m+h)*end<7*10**8,'cone location')
        gap=h-max(m-lo,hi-m)
        check(0<gap<=h<m and abs(m-530000*idx-265000)+h<530000,'domain')
        out.append(Panel(lo,hi,m,S,Q(H,10**6),R,pct,Q(R*pct,100*gap)))
    check((out[0].lo,out[-1].hi,len(out))==(0,10600000,98),'total range')
    for p in out:
        check(0<p.pct<100 and 0<p.R<100000 and p.lo<p.hi and p.slope>p.delta,'slope')
        check(p.centre(p.lo)-p.R>352000000 and p.centre(p.hi)+p.R<420000000,'dominance')
    for a,b in zip(out,out[1:]):
        check(a.hi==b.lo and abs(a.centre(a.hi)-b.centre(b.lo))+min(a.error,b.error)<max(a.R,b.R),'join')
        check(abs(a.centre(a.hi)-b.centre(b.lo))+b.error<a.R or abs(a.centre(a.hi)-b.centre(b.lo))+a.error<b.R,'root containment')
    check(all(p.slope-p.delta>Q('3.47') and p.error<=8100 for p in out),'advertised slope or radius')
    check(sum(2*p.error*10000<=79000000 for p in out)==42,'pointwise width comparison')
    bound=min(p.slope-p.delta for p in out)
    check(bound==Q(23191,6675)>Q('3.4743071161')>Q('3.4743'),'slope floor')
    check(min(p.slope-p.delta for p in out[14:])>Q('5.060046'),'finite slope')
    check(sum(2*p.error*10000<79000000 for p in out)==42,'strict comparison')
    check(max(p.error for p in out)==8100 and Q(79000000,16200)==Q(395000,81),'worst width')
    check(Q('4876.535')<Q(395000,81)<Q('4876.545'),'two decimal places')
    print('PASS slope >= 23191/6675 > 3.4743071161, width gain 4876.54, 42/98 strictly above 10000')
    check(abs(NEWTON*10**9-out[0].S)+Q('1e-5')<out[0].error,'Newton join')
    print('PASS 98 windings, 97 spectral joins, strictly positive derivatives')
    print('Minimum slope bound',float(min(p.slope-p.delta for p in out)),'maximum radius',float(max(p.error for p in out)/10**9))
    return out

def stats(out):
    for q in [Q('0.00014'),NS,Q('.0106')]:
        p=next(p for p in out if p.lo<=q*10**9<=p.hi)
        a,b=p.enclosure(q*10**9)
        if q==NS:
            check(p.lo<(NS-D)*10**9<(NS+D)*10**9<p.hi and p.slope<6,'fold panel')
            a-=6*D
            b+=6*D
            check(Q('.409469')<a<b<Q('.409481'),'fold exponent')
        if q==Q('.0106'):
            check(Q('.410053')<a<b<Q('.410063'),'right endpoint')
        print('kappa',float(q),'growth',float(a),float(b),'density decades',float(4/b),float(4/a))
    check(Q('.352')<NEWTON-Q('1e-14') and Q('11.355')<4/(NEWTON+Q('1e-14'))<4/(NEWTON-Q('1e-14'))<Q('11.365'),'Newton decades')
    check(Q('9.765')<4/Q('.409481')<4/Q('.409469')<Q('9.775'),'fold decades')
    print('PASS s_pol > 0.352 > 1/3 >= s_ax')

def table(out):
    rows=['lo_e-9\thi_e-9\tmid_e-9\ts_mid_e-9\tpredictor_slope\tcount_radius_e-9\troot_radius_e-9\tslope_lower\tslope_upper']
    for p in out:
        low=(p.slope-p.delta)*10**6
        high=(p.slope+p.delta)*10**6
        rows.append('\t'.join(map(str,[p.lo,p.hi,p.mid,p.S,f'{float(p.slope):.6f}',p.R,f'{float(p.error):.2f}',f'{float(low//1)/10**6:.6f}',f'{float(-(-high//1))/10**6:.6f}'])))
    return '\n'.join(rows)+'\n'

def replay():
    vis=receipt('visibility')
    anchor=receipt('anchor')
    visibility(vis,anchor)
    out=panels(receipt('small'),receipt('spectrum'))
    stats(out)
    return out
