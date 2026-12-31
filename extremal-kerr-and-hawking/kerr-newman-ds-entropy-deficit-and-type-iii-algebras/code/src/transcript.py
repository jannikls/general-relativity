if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
"""Re-index fresh outputs by physical evaluation. No verifier imports."""
import re
from pathlib import Path
from fractions import Fraction
from flint import ctx,arb
ctx.prec=800
def require(cond,tag):
    if not cond: raise ValueError(tag)
def box(t):
    c,e=(Fraction(i) for i in t.split(' +/- '))
    require(e>=0,'radius')
    return c-e,c+e
def join(vals):
    low=max(p[0] for p in vals); high=min(p[1] for p in vals)
    require(low<=high,'empty intersection')
    return low,high
def ball(t):
    a,b=t
    def toA(d):return arb(d.numerator)/d.denominator
    return toA(a)+arb(0,toA(b-a).upper())
a=arb(99)/100
r=1+(1-a*a).sqrt()
theta=(r-1)/(4*arb.pi()*r)
store={}
def keep(key,items):
    for i,b in enumerate(items):
        store.setdefault((key,i),[]).append(b)
def mode(raw,p,w):
    require(raw.startswith(f'p {p} 100w '),'spin')
    printed=raw.split(' steps')[0].split('100w ')[1]
    require((ball(box(printed[1:-1])) if printed.startswith('[') else arb(int(printed))).overlaps(100*w),'frequency')
    vals=list(map(box,re.findall(r'\[([^]]+)\]',raw.split(' lambda ')[1])))
    require(len(vals)==6,'size')
    l,g,x,n,gen,slack=map(ball,vals)
    mu=p*a/(2*r)
    bias=(w-mu)/theta
    occ=g/bias.expm1()
    area=-bias*occ
    lower=(1+occ).log()
    rad=lower+occ*(1+1/occ).log()
    require(bias.overlaps(x) and g*bias>0 and g<1 and g.rad()<arb('1e-10'),'greybody')
    require(occ>0 and occ.overlaps(n) and (area+rad).overlaps(gen) and slack>0 and (area+rad-lower).overlaps(slack),'entropy')
    return vals,[area,rad,area+rad,lower]
def node(N,k):
    z=arb.legendre_p_root(N,k)
    v,h=arb(0),arb(1)
    for i in range(1,N+1):v,h=h,((2*i-1)*z*h-(i-1)*v)/i
    require(h.contains(0),'Legendre zero')
    return z,2*(1-z*z)/(N*v)**2
base=Path('../logs')
for host in ('runA','runB','runC'):
    lines=iter((base/f'scattering-{host}.txt').read_text().splitlines()[2:])
    for bits in (256,512):
        require(next(lines)==f'bits={bits}','precision')
        for R in [56,71]:
            for p,k in [(1,35),(2,75),(1,48),(2,93)]:
                vals,_=mode(next(lines),p,arb(k)/100)
                keep((p,k,R),vals)
            require(next(lines)==f'PASS {bits} {R}','radius')
        for p in [1,2]:
            mu=p*a/(2*r)
            for N in [12,24]:
                for tag,offset,width in [('amp',0,mu),('abs',mu,arb(9)/100)]:
                    total=[arb(0)]*4
                    for k in range(N):
                        node_x,weight=node(N,k)
                        vals,d=mode(next(lines),p,offset+width*(node_x+1)/2)
                        keep((p,N,tag,k),vals)
                        total=[x+y*width*weight/(4*arb.pi()) for x,y in zip(total,d)]
                    raw=next(lines)
                    require(raw.startswith(f'SUM {p} {N} {tag} '),'sum label')
                    vals=[box(y) for y in re.findall(r'\[([^]]+)\]',raw)]
                    require(len(vals)==4 and all(ball(v).overlaps(x) for v,x in zip(vals,total)),'quadrature')
                    keep((p,N,tag),vals)
        require(next(lines)==f'PASS Gauss {bits} 56','end')
        print(host,bits,'152 mode checks, 8 sums, 144 nodes and derivative weights OK')
    require(next(lines,None) is None,'extra entries')
    for prefix,count in [('fields','CHECKS passed 2655 failed 0'),('dimensions','4D exact physical interior 2355 charged rotating equality 787')]:
        require((base/f'{prefix}-{host}.txt').read_text().splitlines().count(count)==2,'counts')
require(len(store)==944 and all(len(v)==6 for v in store.values()),'coverage')
for v in store.values():join(v)
dual=0
for key,j in store:
    if key[-1]==56 and len(key)==3:
        join(store[key,j]+store[key[:2]+(71,),j])
        dual+=1
require(dual==24,'dual')
print('Exact rational common intersections',len(store),'both radii',dual)
names=[]
for f in Path('.').glob('*.lean'):
    for l in f.read_text().splitlines():
        if l.startswith('namespace '):ns=l.split()[1]
        if l.startswith('theorem '):names.append(ns+'.'+l.split()[1])
build=(base/'build.log').read_text()
inventory=re.findall(r"^'(.+)' depends on axioms: \[(.*)\]$",build,re.M)
require(len(set(names))==len(names)==115 and sorted(names)==sorted(n for n,ax in inventory),'inventory')
require(all(set(ax.split(', '))=={'propext','Quot.sound','Classical.choice'} for n,ax in inventory),'dependencies')
print('115 distinct named proofs matched, standard dependencies only')
print('PASS')
