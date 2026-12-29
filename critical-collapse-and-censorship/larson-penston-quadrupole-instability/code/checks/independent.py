#!/usr/bin/env python3
"""Read-only calculation. No network. Supply --full to repeat all independent ODE solves."""
import os,sys
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",GRPROOF_LOCAL_MAX_THREADS="2",
                  PYTHONDONTWRITEBYTECODE="1",VECLIB_MAXIMUM_THREADS="1")
sys.dont_write_bytecode=True
from pathlib import Path
import tempfile,hashlib,re,csv,subprocess,shutil
from decimal import Decimal as D,getcontext
from fractions import Fraction as Q
import algebra,tensor,exterior,sonic,strip,newtonian,midpoints
from trials import threshold
getcontext().prec=95
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
T=ROOT.parent
def must(cond,why):
    if not cond: raise AssertionError(why)
def digest(b):return hashlib.sha256(b).hexdigest()
def sha(p):return digest(p.read_bytes())
def invoke(args,cwd=ROOT):
    return subprocess.check_output(args,cwd=cwd,text=True,stderr=subprocess.STDOUT)
def fail(fn,label):
    try:fn()
    except AssertionError:print('REJECT',label)
    else:raise RuntimeError('missed corruption '+label)
def pair(row):
    m=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',row)
    a,b,e=map(int,m.groups())
    must(a<=b,'interval')
    return Q(a,10**e),Q(b,10**e)
def enclose_g(rec,q):
    # Bound sqrt(q) by comparing squared positive rationals.
    w=pair(rec[3])
    err=Q('1e-42')
    must(w[1]<-err and (-w[0]-err)**2<q<(-w[1]+err)**2,'outgoing residual')
    must(max(map(abs,pair(rec[6])))<=Q('1e-41'),'stationary residual')
    bound=(err+Q('5e-83'))/7+Q(3,7)*Q('1e-41')
    must(bound<Q('1e-41'),'Newton inclusion')
def background():
    records=[l.split() for l in (T/'visibility.release').read_text().splitlines()]
    rec=records[0]
    enclose_g(rec,Q(threshold))
    r=Q('1e-42')/4+Q('1e-82')/8
    decimal=Q('0.010485125355808154923292571600749963167234')
    must(r<Q('3e-43') and abs(Q(threshold)-decimal)+r< Q('5e-43'),'rounding')
    print('PASS 41 significant digits by residual / slope with convexity correction')
    fail(lambda:enclose_g(rec,Q(threshold)+Q('1e-40')),'threshold moved by 1e-40')
    def at(j,q):
        r=records[1+j]
        t=(q*10**6-265-530*j)/530
        must(abs(t)<=1 and int(r[1])==j,'background disk')
        ans=[]
        for start in [7,20]:
            center=rad=Q(0)
            for i,interval in enumerate(r[start:start+12]):
                l,h=pair(interval)
                center+=(l+h)*t**i/2
                rad+=(h-l)*abs(t)**i/2
            rad+=pair(r[start+12])[1]
            ans.append((center-rad,center+rad))
        return ans
    def connect(a,b):
        for (u,v),(x,y) in zip(a,b):
            must(max(u,x)<=min(v,y) and max(y,v)-min(x,u)<Q('1e-15'),'shooting join')
    for j in range(1,20):
        q=Q(530*j,10**6)
        connect(at(j-1,q),at(j,q))
    connect(at(19,Q(threshold)),list(map(pair,rec[-2:])))
    an=[l.split() for l in (T/'anchor.release').read_text().splitlines()]
    connect(at(0,Q(0)),[pair(l[1]) for l in an[:2]])
    for r in an[2:]:
        must(min(int(r[1])*x for x in pair(r[2]))>pair(r[3])[1]>0,'Newton sign')
    print('PASS 20 background disks, anchor, 19 joins, fold and reduced Newton inclusion')
    return at
def slope(a,b):
    must(a>0 and b>=0 and Q(148,25)-Q(b,a)>Q(347,100),'slope')
def panels():
    rows=list(csv.reader((T/'curve.tsv').read_text().splitlines(),delimiter='\t'))[1:]
    small=(T/'small.release').read_text().splitlines()
    for i in range(15):must(pair(small[i].split()[2])[1]<0,'cone')
    must(pair(small[16].split()[1])==(-Q('1.397396'),-Q('1.0476')),'unsigned determinant')
    spec=(T/'spectrum.release').read_text().splitlines()
    must(len(rows)==len(spec)+14==98 and len(small)==31,'size')
    out=[]
    for i,row in enumerate(rows):
        l,h,m,S,H,R,E,lo,hi=map(Q,row)
        if i<14:
            j,x,y,pct,count,ds,drive=map(int,small[i+17].split()[1:])
            slope(ds,drive)
            delta=Q(drive,ds)
            must((j,x,y,m,S,H,R)==(i,l,h,0,352156330,Q(148,25),90000),'long interval')
            if i==0:fail(lambda:slope(ds,drive+21),'insufficient derivative margin')
        else:
            j,b,x,y,mid,r,ord0,k,rad,end,pct,count=map(int,spec[i-14].split()[1:])
            must((j,x,y,mid,ord0,Q(k,10**6),rad)==(i-14,l,h,m,S,H,R),'finite interval')
            must(m>r and (m+r)*end<7*10**8 and abs(m-530000*b-265000)+r<530000,'finite domain')
            gap=r-max(m-l,h-m)
            must(gap>0,'Cauchy radius')
            delta=E/gap
        must(l<h and count==1 and 0<E==R*pct/100<R<100000,'count and circle')
        must(lo==(H-delta)*10**6//1/Q(10**6) and hi==-(((-H-delta)*10**6)//1)/Q(10**6),'rounding')
        left=S+(l-m)*H
        right=S+(h-m)*H
        must(left-R>352000000 and right+R<420000000 and H-delta>Q('3.47'),'window')
        if out:
            prev=out[-1]
            d=abs(left-prev[6])
            must(prev[1]==l and (d+prev[4]<R or d+E<prev[3]),'spectral knot')
        out.append((l,h,H-delta,R,E,left,right,H+delta))
    must(out[0][0]==0 and out[-1][1]==10600000,'coverage')
    bound=min(p[2] for p in out)
    maxerr=max(p[4] for p in out)
    good=sum(p[4]*20000<=79000000 for p in out)
    must(maxerr==8100 and good==42,'headline')
    print('PASS 98 local counts and 97 inclusions, lower slope',bound,float(bound),'finite minimum',float(min(p[2] for p in out[14:])))
    print('PASS worst radius',float(maxerr/10**9),'pointwise width ratio',float(39500000/maxerr),'panels at least 10000x',good)
    return out
def unpack(line):
    a=line.split()
    must(len(a)%2==0 and a[0]=='q' and len(set(a[::2]))==len(a)//2,'sample syntax')
    d=dict(zip(a[::2],map(D,a[1::2])))
    must(all(v.is_finite() for v in d.values()),'nonfinite')
    return d
def trial_set(directory,label,rawsource,rawdata):
    lines=Path(label+'.log').read_text().splitlines()
    must(lines[:2]==[sha(rawsource)+'  shoot.cpp',sha(rawdata)+'  trials'],'numerical source seal')
    vals=list(map(unpack,lines[2:]))
    for op,v in zip(rawdata.read_text().splitlines(),vals,strict=True):
        j,q,order,task,n=op.split()
        must(v['q']==D(q) and v['N']==D(order),'arguments')
        if task=='min':must(v['curvature']>0 and -7<v['V']<-6,'regular minimum')
        else:
            must(abs(v['f'])<D('1e-22') and D('.352')<v['s']<D('.42'),'eigenresidual')
            if task=='check':
                must(v['below']<0<v['above'] and abs(v['jump'])>100*abs(v['above']),'spoiled matching')
    print('PASS',label,len(vals),'cases',sha(rawsource))
    return vals
def local_run(folder,source,trial,expected,subset):
    exe=folder/'solver'
    invoke(['sh','build.sh',str(source),'-o',str(exe)])
    for i in subset:
        j,*args=trial.read_text().splitlines()[i].split()
        obs=unpack(invoke([str(exe),*args],folder))
        for k,x in expected[i].items():
            must(abs(x-obs[k])<(D('1e-90') if k=='G' else D('1e-65')),'fresh replay '+str((i,k,x,obs[k])))
    print('PASS fresh GMP solves',len(subset),'from',source.name)
def in_panel(row,v):
    x=Q(v['q'])*10**9
    l,h,lb,R,E,left,right,ub=row
    must(l<=x<=h,'q domain')
    dist=abs(Q(v['s'])*10**9-left-(right-left)*(x-l)/(h-l))
    must(dist<E,'predictor violation')
    return float(dist/E)
def tests(folder,rows,at,full):
    shutil.copy('shoot.cpp',folder)
    (folder/'trials').write_text(invoke([sys.executable,'-B','trials.py']))
    for f in ('refine.py','polish.py'):invoke([sys.executable,'-B',str(ROOT/f)],folder)
    old=trial_set(folder,'independent',folder/'shoot.cpp',folder/'trials')
    new=trial_set(folder,'focused',folder/'focused.cpp',folder/'focused.trials')
    sweep=trial_set(folder,'polished',folder/'polished.cpp',folder/'polished.trials')
    must((T/'midpoints.tsv').read_text()==midpoints.render(),'comparison table')
    must(len(old)==119 and len(new)==17 and len(sweep)==98,'number of trials')
    for i in range(3):
        must(abs(old[i]['G']-old[i+3]['G'])<D('1e-62'),'V chart convergence')
    gl,g0,gr=[v['G'] for v in old[3:6]]
    deriv=(gr-gl)*D('5e40')
    must(gl<0<gr and abs(g0)<D('1e-50') and 4<deriv<10,'fold')
    print('V chart G(-), G(0), G(+)',*(f'{v:.18E}' for v in [gl,g0,gr]))
    print('V chart derivative',f'{deriv:.18f}','interpolated q',f'{threshold-g0/deriv:.63f}')
    for j in [3,4,5]:
        v=old[j]
        for (lo,hi),k in zip(at(19,Q(v['q'])),['n','a']):must(lo<Q(v[k])<hi,'fold data')
    for v in new:
        for i,row in enumerate(rows):
            if row[0]<=Q(v['q'])*10**9<=row[1]:in_panel(row,v)
    sonic.check(folder,new[:7])
    for i in range(5):
        must(abs(old[[17,11,14,8,6][i]]['s']-new[i+2]['s'])<D('1e-21'),'refined positive pressure')
    must(abs(new[0]['s']-new[-1]['s'])<D('1e-59'),'refined Newton')
    s0=D('.35215633033616426953531')
    must(abs(new[0]['s']-s0)<D('1e-14'),'Newton bracket')
    must(abs(old[20]['s']-s0)>D('1e-14'),'low order diagnostic')
    print('REJECT underresolved q=0 order 114, displacement',f"{old[20]['s']-s0:.9E}")
    print('PASS independently refined q=0, orders 160 and 282, cutoff z=1e38')
    for v in new[:7]:
        print('q',v['q'],'s',f"{v['s']:.60f}",'lambda',f"{v['ratio']*(1-v['s']):.10f}")
    for i,j in [(0,1),(7,8),(9,10),(11,12),(13,14),(15,6)]:
        a,b=new[i],new[j]
        slope_num=(b['s']-a['s'])/(b['q']-a['q'])
        touched=[p for p in rows if p[0]<=Q(b['q'])*10**9 and Q(a['q'])*10**9<=p[1]]
        must(min(p[2] for p in touched)<Q(slope_num)<max(p[7] for p in touched),'secant')
        print('slope diagnostic',a['q'],b['q'],f'{slope_num:.12f}')
    for i in [6,8,11,14,17,20]:
        x=old[i]
        print('REJECT at q',x['q'],'f(s-1e-8), f(s+1e-8), f(spoiled sonic match)',*(f'{x[k]:.6E}' for k in ('below','above','jump')))
    emax=0
    for i,(p,v) in enumerate(zip(rows,sweep,strict=True)):
        must(Q(v['q'])*2*10**9==p[0]+p[1],'midpoint')
        emax=max(emax,in_panel(p,v))
        in_panel(p,old[21+i])
        must(abs(old[21+i]['s']-v['s'])<D('1e-9'),'convergence')
        for (lo,hi),k in zip(at(int(v['q']*10**6//530),Q(v['q'])),['n','a']):
            must(lo<Q(v[k])<hi,'shooting model')
        must(v['ratio']*D('.580')>1 and v['ratio']*D('.659')<2,'index')
        if i:
            prev=sweep[i-1]
            ds=(v['s']-prev['s'])/(v['q']-prev['q'])
            must(min(rows[i-1][2],p[2])<Q(ds)<max(rows[i-1][7],p[7]),'cross-panel secant')
    print('PASS 98/98 refined midpoints and shooting pairs. Largest fraction of error allowance',emax)
    print('Largest last-degree diagnostic at final secant iterates',f"{max(v['last'] for v in sweep):.6E}")
    fail(lambda:in_panel(rows[0],dict(sweep[0],s=sweep[0]['s']+D('2e-5'))),'root displaced by 2e-5')
    for source,data,ref,selection in [('shoot.cpp','trials',old,[3,5]),('focused.cpp','focused.trials',new,[15]),('polished.cpp','polished.trials',sweep,[])]:
        if selection or full:local_run(folder,folder/source,folder/data,ref,range(len(ref)) if full else selection)
def main():
    must(sys.argv[1:] in ([],['--full']),'usage: python3 -B independent.py [--full]')
    at=background()
    rows=panels()
    tensor.derive()
    algebra.run()
    newtonian.run()
    strip.run(T)
    exterior.run()
    with tempfile.TemporaryDirectory() as d:
        tests(Path(d),rows,at,'--full' in sys.argv)
    print('PASS independent calculations and controls')
if __name__=='__main__':main()
