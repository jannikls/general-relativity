"""Write the manuscript table bodies from directed intervals in a new directory."""
if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import re,csv,json,ast,sys
from flint import arb as R, ctx
from decimal import Decimal as D
ctx.prec=512
ctx.threads=1
dst=Path(sys.argv[1])
dst.mkdir()
log=(dst/'rounding.tsv').open('w')
print('table','row','value','enclosure','check',sep='\t',file=log)
def record(t,x,how='nearest'):
    print(table,key,t,x.str(23),how,sep='\t',file=log)
    return t
def fixed(x,d):
    t=f'{D(x.mid().str(35,radius=False)):.{d}f}'
    assert abs(x-R(t))<R(10)**(-d)/2,(key,x,t)
    return record(t,x)
def sci(x):
    v,n=f'{D(x.mid().str(35,radius=False)):.2E}'.split('E')
    n=int(n)
    assert abs(x/R(10)**n-R(v))<R('.005')
    record(v+'e'+str(n),x)
    return v+r'\times10^{'+str(n)+'}' if n else v
def body(name,rows):
    (dst/(name+'.tex')).write_text(''.join(' & '.join(('$'+str(v)+'$') for v in row)+r' \\'+'\n' for row in rows))
def balls(s): return [R(v) for v in re.findall(r'\[[^\]]+\]',s)]
def lines(f):return Path(f).read_text().splitlines()
table='spectrum'
spec=list(map(json.loads,lines('logs/setC-512.jsonl')[1:]))
r=R(2)**-64
def ball(s):return R(s)+R(0,r)
rows=[]; bounds=[]
for a,b,c in zip(spec[:14],lines('logs/setC-512.infinite')[2:-1],lines('logs/setC-256.infinite')[2:-1],strict=True):
    l,m=a['l'],a['m']
    key=f'{l},{m}'
    x,y=map(ball,a['z'])
    t,u=map(ball,a['L'])
    assert y<0
    rows.append([l,m,fixed(x,10),fixed(-y,10),fixed(-1/y,4),fixed(t,7),fixed(u,7)])
    pair=list(zip(balls(b),balls(c),strict=True))
    def ceiling(k,d,scale=1):
        p,q=pair[k]
        v=p.union(q)*scale
        n=int(float(v)*10**d)+1
        assert R(n)/10**d>v
        return record(f'{D(n)/D(10)**d:.{d}f}',v,'upper')
    bounds.append([l,m,ceiling(2,3),ceiling(3,3,10**9),ceiling(6,3),ceiling(7,2,10**6),ceiling(8,2,10**6)])
body('modes',rows)
body('bounds',bounds)
key='2,0'
for x,d,value in zip(spec[6]['z']+spec[6]['L']+spec[16]['z'],[14,15,14,17,14,14],['0.97789439471188','-0.000330117539617','6.00893336704759','-0.00000992027526908','0.48395890169614','-0.09668428914673']):
    assert fixed(ball(x),d)==value
for z,t,eps in zip([-1/ball(spec[6]['z'][1]),ball(spec[6]['z'][0])/ball(spec[16]['z'][0]),ball(spec[16]['z'][1])/ball(spec[6]['z'][1])],['3029.224079280121','2.020614542442824667','292.8783767713450'],['5.04e-13','6.70e-19','9.66e-14']):
    assert abs(z-R(t))<R(eps),(z,t)
    record(t+' +/- '+eps,z,'contains')
keys=[('LVK',37,35),('LVK',20,6),('LVK',10,1.4),('ET',30,3),('LISA',1e6,1e5),('LISA',1e6,1e4),('ET',30.01,30),('LISA',1001000,1e6),('LISA',1e6,10)]
grid={(a['det'],*a['masses']):a for a in map(json.loads,lines('logs/setC-512-PN.jsonl')[1:])}
assert set(grid)==set(keys)
table='trials'
trials=[];signs=[];support=[];history=[]
data=lines('evidence/overlap.log')
lookup={ast.literal_eval(data[k]):[balls(a) for a in data[k+1:k+4]] for k in range(0,24,4)}
starts=[x.split() for x in lines('evidence/optimizer.log') if x.startswith('EXIT ')]
brackets=[('46.983','46.985'),('25.588','26.162'),('11.191','18.637'),('9.174','20.145'),('25.226','31.603'),('9.824','30.554')]
for i,key in enumerate(keys):
    name=r'\mathrm{'+chr(65+i)+'}'
    z=grid[key]
    group=[x for x in starts if (x[1],float(x[2]),float(x[3]))==key]
    assert len(group)==8
    best=max(group,key=lambda x:D(x[-1]))
    history.append([name,sum(x[6]=='True' for x in group),sum(x[8]=='True' for x in group),best[9],r'\mathrm{'+('stop' if best[8]=='True' else 'limit')+'}',fixed(R(best[-1]),6)])
    assert (best[8]=='False')==(i in (0,1,3,6,7))
    if i>=6:continue
    space,curves,values=lookup[key]
    lo,hi=brackets[i]
    ff,cap,left,right=values
    assert 9<R(lo)<left<right<R(hi)<47
    record(lo,left,'lower');record(hi,right,'upper')
    assert all(v>0 for v in curves[:2]) and all(v<0 for v in curves[2:4])
    low,high=map(R,z['band'])
    cut=R(z['fit']['fit_isco'])
    if i<2:
        assert cut<low
        power=r'\text{empty}'
    else:
        assert low<cut<high and 0<space[-1]<R('.084')
        power=fixed(space[-1],7)
    trials.append([name,fixed(space[0],6),fixed(ff,8),fixed(cap,8),'['+lo+','+hi+']',fixed(cut,9 if i>=4 else 3),power])
    signs.append([name,fixed(curves[2],5),fixed(curves[3],5),fixed(curves[4],12 if i>=4 else 7),fixed(curves[5],12 if i>=4 else 7)])
    support.append([name,fixed(low,9 if i>=4 else 0),fixed(high,9 if i>=4 else 3),fixed(R(z['dip_start']),3),fixed(R(z['time_ratio']),5),fixed(R(z['fit']['eta']),6),fixed(R(z['fit']['slope']),4)])
body('trials',trials);body('signs',signs);body('bands',support);body('history',history)
table='Fisher'
raw=list(csv.DictReader(open('data/continuous.csv')))
for p in (2,6):
    rows=[]
    for i,key in enumerate(keys):
        group={x['term']:R(x[f'SNR{p}_arb']) for x in raw if (x['det'],float(x['m1']),float(x['m2']))==key}
        assert len(group)==10
        rows.append([r'\mathrm{'+chr(65+i)+'}']+[sci(group[t]) for t in 'linear_dip heat25 heat35 heat40 heat S3 M4 S2sq Love neutral_sum'.split()])
    for j in (0,1):body('projection%d%d'%(p,j),[[x[0]]+x[1+5*j:6+5*j] for x in rows])
binary=[r'LVK $37+35$',r'LVK $20+6$',r'LVK $10+1.4$',r'ET $30+3$',r'LISA $10^6+10^5$',r'LISA $10^6+10^4$']
for tab in ['trials','signs','bands']:
    file=dst/(tab+'.tex')
    ans=[]
    for j,(row,label) in enumerate(zip(file.read_text().splitlines(),binary,strict=True)):
        prefix,values=row.split(' & ',1)
        ans.append(prefix+(' & ' if tab=='bands' else r'\enspace ')+label+' & '+values)
    file.write_text('\n'.join(ans)+'\n')
print('PASS spectral data, infinite bounds, comparisons, trial and projection tables')
