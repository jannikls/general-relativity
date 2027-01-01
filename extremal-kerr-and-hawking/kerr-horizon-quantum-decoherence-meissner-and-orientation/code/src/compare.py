"""Cross-run comparison of serialized balls."""
import re, flint, itertools
from flint import arb as A,ctx
ctx.prec=640
ctx.threads=1
print('verification',flint.__version__,ctx.prec)
runs={}
fields=dict(modes=(2,5),splits=(2,6),absolute=(3,5),ratios=(3,5),mid=(3,4),floor=(2,2),SI=(3,5))
def require(ok, detail):
    if not ok: raise ValueError(detail)

def layout(bits):
    for a in '0 1e-40 0.1 0.5 0.9 0.99 0.9999 0.99999999999999999999 1'.split():
        yield ('modes',a)
        yield ('splits',a)
    yield tuple('positive intervals 4101/4101 [1/4096,4095/4096]'.split())
    for r,L in [('6',48),('10',32),('100',15),('1000',10),('100000',7)]:
        for a in ('0 0.5 0.9 0.99 0.9999 1' if r=='10' else '0 1').split():
            yield ('tail',r,a,str(L+(6 if bits==512 else 0)))
            for f in ('mid','absolute','ratios'): yield (f,r,a)
            if a=='1': yield ('floor',r)
            if r=='10':
                for mass in ('10','4000000','6500000000'): yield ('SI',mass,a)
    yield ('PASS',str(bits))

nodes=set()
tails={}
for name in ['series-a','series-b','series-c']:
    with open(name+'.log') as src:
        lines=iter(line.strip() for line in src if line.strip() and
                   not line.startswith('tar: Ignoring unknown extended header keyword '))
        for bits in (256,512):
            header=next(lines,'').split()
            require(len(header)==9 and header[0]=='host' and header[-2:]==[str(bits),'1'],header)
            if bits==256:
                require(header[1] not in nodes,header)
                nodes.add(header[1])
                machine=header[1:-2]
            require(header[1:-2]==machine,header)
            run=runs[name,bits]={}
            for row in layout(bits):
                line=next(lines,'')
                z=re.findall(r'\[[^\]]+\]|\S+',line)
                f=row[0]
                count=fields[f][1] if f in fields else int(f=='tail')
                require(tuple(z[:len(row)])==row and len(z)==len(row)+count,(name,bits,row,line))
                for i,v in enumerate(z[len(row):]):
                    tag=(*row,i)
                    t=A(v)
                    require(t.is_finite(),tag)
                    if f=='tail':
                        require(0<t and t<A('1e-25') and t.rel_accuracy_bits()>=52,tag)
                        for old in tails.setdefault(tag,[]): require(old.overlaps(t),tag)
                        tails[tag].append(t)
                        continue
                    zero=((f=='modes' and row[1]=='1' and i in (0,2)) or
                          (f=='splits' and row[1]=='1' and i==0) or
                          (f=='mid' and row[2]=='0' and i==3) or
                          (f in ('absolute','ratios','SI') and row[2]=='1' and i==0))
                    if zero: require(t.contains(0) and abs(t)<A('1e-25'),tag)
                    else: require(t.rel_accuracy_bits()>=52 and
                                  (t<0 if f=='mid' and i==3 else t>0),tag)
                    require(tag not in run,tag)
                    run[tag]=t
            require(len(run)==395,(name,bits))
        end=next(lines,'')
        require((not end or re.fullmatch(r'CLEANED /tmp/[^/\s]+',end)) and not next(lines,''),name)
for (a,r),(b,s) in itertools.combinations(runs.items(),2):
    require(set(r)==set(s),(a,b))
    for tag in r: require(r[tag].overlaps(s[tag]),(a,b,tag,r[tag],s[tag]))
    print(a,b,len(r),'overlap')
u=runs['series-c',512]
for tag,t in u.items():
    if tag[0]=='floor' or (tag[0] in ['SI','ratios'] and tag[1:] and tag[2] in ['0','0.5','0.9','0.99','0.9999','1']):
        if tag[-1]==0:
            print(*tag[:-1],*[u[(*tag[:-1],j)].str(11,radius=False) for j in range(fields[tag[0]][1])])
print("PASS all 15 pairs")
