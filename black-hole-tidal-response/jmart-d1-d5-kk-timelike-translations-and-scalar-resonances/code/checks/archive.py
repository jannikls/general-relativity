if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Audit the sealed JSON and numeric printouts independently, including labels."""
import json,re,csv,ast
from pathlib import Path
from flint import arb as R, acb as C, ctx
ctx.prec=512
ctx.threads=1
def check(ok,*why):
    if not ok: raise ValueError(why)
def strict(items):
    d=dict(items)
    check(len(items)==len(d),'repeated JSON key')
    return d
def rows(file):
    return [json.loads(l,object_pairs_hook=strict) for l in Path(file).read_text().splitlines()]
jobs=[('sol',l,m) for l in range(4) for m in range(-l,l+1) if (l,m) not in [(3,-2),(3,-1)]]
jobs.extend(('Kerr',2,m) for m in range(-2,3))
jobs.append(('Schw',2,0))
grid=[(x[1],float(x[2]),float(x[3])) for x in map(str.split,open('data/fits.txt'))]
def labels(rr): return [(x['det'],*x['masses']) for x in rr]
def values(line): return [R(v) for v in re.findall(r'\[[^\]]+\]',line)]
def compare(x,y):
    if type(x)==list:
        for a,b in zip(x,y,strict=True): compare(a,b)
    elif type(x)==dict:
        check(x.keys()==y.keys())
        for k in x: compare(x[k],y[k])
    elif type(x)==str and x not in ('LVK','ET','LISA'):
        a,b=R(x),R(y)
        check(a.is_finite() and b.is_finite() and a.overlaps(b),a,b)
    else: check(x==y)
modes=[]; grids=[]; fish=[]; cont=[]
for h,host in [('setA','runA'),('setB','runB'),('setC','runC')]:
    for bits in (256,512):
        tag='logs/'+h+'-'+str(bits)
        meta,*q=rows(tag+'.jsonl')
        check(meta['host']==host and meta['bits']==bits and meta['threads']==1 and meta['lib']=='3.6.0' and meta['flint']=='0.9.0')
        check([(x['case'],x['l'],x['m']) for x in q]==jobs)
        for x in q:
            z=C(*x['z'])
            check(z.is_finite() and z.imag<0 and C(*x['L']).is_finite() and abs(1+z.imag*R(x['decay']))<R('1e-14'))
            check(R(x['jac'])>0 and abs(R(x['cf']))<R('1e-65') and abs(R(x['ang']))<R('1e-45'))
            check(0<=R(x['shoot'])<R('1e-21') and R(x['control'])>R('1e-14'))
            check(len(x['shifts'])==3 and all(R(a).is_finite() for a in x['shifts']))
            check(R(x['asymptotic_last']).is_finite() and x['seconds']>=0)
        modes.append([(x['z'],x['L']) for x in q])
        check(modes[-1]==modes[0])
        for ext,header,footer in [('check','','finite'),('infinite',' n 100000 size 62','infinite')]:
            data=Path(tag+'.'+ext).read_text().splitlines()
            check(data[0]==str(meta)+header and len(data)==17 and data[-1]=='PASS 14 '+footer+' systems')
            for j,line in enumerate(data[2:-1]):
                l,m,*vals=line.split('\t')
                check((int(l),int(m))==jobs[j][1:])
                balls=list(map(R,vals))
                check(len(balls)==(9 if header else 6) and all(t.is_finite() and t>0 for t in balls))
                if header: check(balls[2]<R('.782') and balls[-2]<R('5.84e-5') and balls[-1]<R('2.34e-4'))
                B,res,det,inv,step,lip=balls[-6:]
                outer=R(2)**-38
                r=R(2)**(-64 if header else -128)
                check(step<1 and lip<1 and step.overlaps(inv*(res/r+B*r/outer/(outer-r))) and lip.overlaps(4*inv*B*r/outer/(outer-2*r)))
        pm,*pn=rows(tag+'-PN.jsonl')
        fm,*fr=rows(tag+'.fisher')
        check(fm==dict(bits=bits,host=host,threads=1) and pm==dict(fm,n=4096))
        check(labels(pn)==labels(fr)==grid)
        for p,f in zip(pn,fr):
            check(len(p['fisher'])==10 and p['fisher'].keys()==f['fisher'].keys())
            for key,vals in f['fisher'].items():
                check(len(vals)==2 and len(p['fisher'][key])==3)
                for x,y in zip(vals,p['fisher'][key][1:]):
                    check(R(x)>0 and abs(R(x)/R(y)-1)<R('6.02e-6'))
        grids.append(pn); fish.append(fr)
        lines=Path(tag+'.continuous').read_text().splitlines()
        check(lines[0]==f'precision {bits} threads 1 host {host}' and len(lines)==10 and lines[-1]=='PASS continuous overlap bounds')
        entries=[]
        for line,fit in zip(lines[1:-1],[x for x in pn if 'fit' in x],strict=True):
            d,m,n=line.split()[:3]
            check((d,float(m),float(n))==labels([fit])[0])
            sf,ff,cap,lo,hi=values(line)
            b=fit['fit']
            check(sf.overlaps(R(b['slope'])) and abs(ff-R(b['ff']))<R('1e-5'))
            check(9<lo<hi<47 and R('.945')<ff<cap<R('.9979595'))
            check(lo.overlaps(3/(1-ff**2).sqrt()) and hi.overlaps(3/(1-cap**2).sqrt()))
            entries.append(re.findall(r'\[[^\]]+\]',line))
        cont.append(entries)
        print(tag,'20 identical center pairs, 14+14 bound rows, 9 PN, 180 Fisher, 8 trials checked')
for collection in (grids,fish,cont):
    for j,item in enumerate(collection):
        for other in collection[:j]: compare(item,other)
fine=rows('logs/fine-PN.jsonl')
check(labels(fine[1:])==grid and fine[0]['n']==8192)
print('All 15 host/precision pairings checked for each numeric collection.')
print('PASS archive')
