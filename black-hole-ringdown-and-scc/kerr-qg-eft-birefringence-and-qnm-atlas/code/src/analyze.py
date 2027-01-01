"""Read only locally produced certificates. No reference frequency tables."""
from verify import require, replay
from pathlib import Path as DataPath
replay(DataPath.cwd())
import json,numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq,minimize_scalar
from flint import ctx,arb
ctx.prec=600
def read(n):return json.load(open(n+'.json'))
def waves(n):
    return {(r['spin'],y['l'],y['m']):y for r in read(n) for y in r['modes']}
def c(z):return complex(*z)
def shift(y,name='half',j=0):return c(y[name][j])
g=waves('grid');rep=waves('repeat');ad=waves('analytic');other=waves('allm');stress=waves('stress')
obs={y['a']:y for y in read('outgoing')}
def delta(x,y):
    # parity-odd eigenvalue pairs are unordered
    def error(a,b,i):return min(abs(a-b),abs(a+b)) if i in (1,4) else abs(a-b)
    return [max(error(shift(x,n,j),shift(y,n,j),j) for n in ('half','plus','minus')) for j in range(5)]
def compare(aa,bb):
    return np.max([delta(y,bb[k]) for k,y in aa.items()],axis=0).tolist()
def crossing(x0,x1,l=2,name='half',op=0,imag=False,rows=g):
    u,v=[shift(rows[a,l,l],name,op) for a in (x0,x1)]
    if op in (1,4) and abs(u+v)<abs(u-v):v=-v
    f=lambda t:t.imag if imag else t.real
    require(f(u)*f(v)<0, (x0,u,v))
    t=f(u)/f(u-v)
    return dict(range=[x0,x1],estimate=x0+t*(x1-x0),value=[(u+t*(v-u)).real,(u+t*(v-u)).imag],endpoints=[f(u),f(v)])
params=[(.2629,.2631),(.8531,.8533),(.328,.3283,3),(.8688,.8691,3),(.3502,.3506,4),(.87,.8704,4),
        (.8353,.8355,2,'plus'),(.8538,.8541,2,'plus',0,True)]
roots=[crossing(*p) for p in params]
for p,r in zip(params,roots):
    rr=crossing(*p,rows=rep);r['refined']=rr['estimate']
    require(abs(r['refined']-r['estimate'])<1e-6, 'analyze.py:32')
for p in [(.2601,.2605,1),(.8465,.8471,1),(.7205,.721,3),(.8341,.8346,4)]:
    roots.append(crossing(p[0],p[1],op=p[2],rows={(a,2,2):y for a,y in obs.items()}))
def frac(y,z):
    w=c(y['w']);return [z.real/w.real,-z.imag/w.imag]
X=sorted(a for a,l,m in g if l==2)
H=CubicSpline(X,[frac(g[a,2,2],shift(g[a,2,2],'plus')) for a in X])
score=lambda t:np.linalg.norm(H(t)/[.02,.1],axis=-1)
median=np.median(score(np.linspace(0,.99,1981)))
weak=minimize_scalar(score,bounds=(.835,.854),method='bounded',options={'xatol':1e-11})
response={a:[frac(y,c(z)) for z in y['response']] for a,y in obs.items()}
def estimate(values,n):
    # Conditional toy likelihood. Independent two-piece errors. Fixed M,chi.
    u,v=values
    dist=lambda t:((u*t-.02)/.02)**2+((v*t+.01)/np.where(v*t+.01>0,.10,.09))**2
    from scipy.integrate import quad
    def area(x):
        return quad(lambda t:np.exp(-.5*1.64485363**2*dist(t)),0,x,epsabs=1e-13)[0]
    def both(x):return area(x)-area(-x)
    z=brentq(lambda x:both(x)-.90*both(1),0,1)
    L=62.7*1.476625*z**(1/n)
    return dict(abs90=z,length_km=L,inverse_eV=1.973269804e-10/L)
forecast=[estimate(coef,n) for coef,n in zip(response[.68],[4,4,6,6,6])]
def checkballs():
    z=0
    for name in ['roots','rings','phases']:
        for a,b in zip(read('arb256')[name],read('arb512')[name],strict=True):
            for k,v in a.items():
                if str(v).startswith('['):
                    require(arb(v).overlaps(arb(b[k])), 'analyze.py:61')
                    z+=1
    dist=0;worst=0
    for a,b in zip(read('poles256')['roots'],read('poles512')['roots'],strict=True):
        require(max(a['inclusion']+b['inclusion'])<1, 'analyze.py:65')
        worst=max(worst,a['difference'],b['difference'])
        for key in ['w','A','coarse_w','coarse_A']:
            def parse(x):
                # str(acb) with optional zero imaginary part
                import re
                tx=re.split(r' (?=[+-] \[)',x)
                if len(tx)==1:return [arb(x),arb(0)]
                return [arb(tx[0]),arb(tx[1][2:-1])*(-1 if tx[1][0]=='-' else 1)]
            for u,v in zip(parse(a[key]),parse(b[key])):
                require(u.overlaps(v), 'analyze.py:75')
                z+=1
        w=complex(*[float(x) for x in parse(b['w'])])
        dist=max(dist,abs(w-c(g[float(a['spin']),a['l'],a['l']]['w'])))
    return dict(overlaps=z,max_gr_difference=dist,max_truncation_change=worst)
spins=sorted(set(a for a,l,m in other))
require(len(spins)==15, 'analyze.py:81')
for a in spins:
    for l in (2,3,4):
        for m in range(-l,l+1):
            require((a,l,m) in (other|g), 'analyze.py:85')
require(len(read('beam'))==60 and len(read('rays')['rays'])==65, 'analyze.py:86')
require(read('lean')['rejected']==89 and read('lean')['theorems']==142, 'analyze.py:87')
fine=waves('final99')
sharp=waves('sharp')
last=waves('verify99')
tight=waves('tight')
tighter=waves('tighter')
require(len(tight)==len(tighter)==4, 'analyze.py:93')
allrows=other|g|ad|fine|tight
require(len(fine)==21 and max(y['cal'] for y in allrows.values())<1.e-7, 'analyze.py:95')
require(all(abs(r['value'][1])>.1 for r in roots[:6]), 'analyze.py:96')
require(all((abs(r['value'][0])+abs(r['value'][1]))>.01 for r in roots), 'analyze.py:97')
require(min(abs(shift(g[t,2,2])) for t in X)>.1, 'analyze.py:98')
require(weak.fun/median<.13, 'analyze.py:99')
require(max(compare({k:v for k,v in rep.items() if k[0]<.9},g))<2.e-6, 'analyze.py:100')
require(max(compare({k:v for k,v in stress.items() if k[0]<.9},other))<1.e-5, 'analyze.py:101')
require(len(allrows)==366 and len(obs)==21 and len(X)==58, 'catalog cardinality')
res=dict(roots=roots,grid_spins=len(X),spins=spins,unique_modes=len(allrows),
         all_m=21*len(spins),max_calibration=max(y['cal'] for y in allrows.values()),
         max_vac=max(y['vac'] for y in allrows.values()),
         max_cf=max(y['cf'] for y in allrows.values()),
         repeat_max=compare(rep,g),critical_max=compare({k:v for k,v in rep.items() if k[0]<.9},g),
         analytic_max=compare(ad,g),stress_max=compare(stress,other),
         final99_vs_sharp=compare(sharp,fine),final99_vs_check=compare(waves('check'),fine),
         final99_vs_verify=compare(last,fine),tight_vs_tighter=compare(tight,tighter),tight_vs_final99=compare(tight,fine),
         final99_vs_sharp_corotating=compare({k:v for k,v in sharp.items() if k[2]>0},fine),
         sample_min_abs_half=min(abs(shift(g[t,2,2])) for t in X),
         psi_spread=max(y['psi_spread'] for y in obs.values()),arb=checkballs(),
         sensitivity=dict(min_at=weak.x,min=weak.fun,median=median,ratio=weak.fun/median,
            at_853=score(.853)/median,at_835=score(.835)/median,at_854=score(.854)/median),
         response=response,illustrative_only=forecast,
         lisa_1pct_km=1e6*1.476625*(.01/abs(response[.68][0][0]))**.25)
print(json.dumps({k:v for k,v in res.items() if k!='response'},indent=1))
print(response[.68],response[.853])
json.dump(res,open('summary.json','w'),allow_nan=False,indent=2)
# Compact portable catalog, one row per distinct mode. See README for column order.
import csv
with open('modes.csv','w') as f:
    z=csv.writer(f);ops=['C3','C2dual','AA','BB','AB']
    z.writerow(['chi','l','m','Re_w','Im_w']+[k+'_'+op+'_'+part for k in ['half','plus','minus'] for op in ops for part in ['Re','Im']]+['source','repeat_max_abs','quality'])
    for key,y in sorted(allrows.items()):
        src=next(n for n,table in [('tight',tight),('final99',fine),('analytic',ad),('grid',g),('allm',other)] if key in table)
        trials=[max(delta(y,table[key])) for table in ([fine,tighter,last] if key in tight else [sharp] if key in fine else [rep,stress]) if key in table]
        flag='sensitive' if key in fine and key[2]<=0 else 'numerical'
        z.writerow(list(key)+y['w']+[v for k in ['half','plus','minus'] for zz in y[k] for v in zz]+[src,max(trials,default=''),flag])
