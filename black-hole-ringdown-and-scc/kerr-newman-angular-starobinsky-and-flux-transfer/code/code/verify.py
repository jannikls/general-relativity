"""Run from the root of the data collection with python-flint."""
"""Read-only crosscheck of replayed numerical records and Lean evidence. Works with -O."""
from pathlib import Path
from decimal import Decimal as D,getcontext
from flint import ctx,arb
from collections import Counter
import json,re
ctx.threads=1
getcontext().prec=100
def check(ok,*message):
    if not ok: raise ValueError(message)
def read(p): return [json.loads(l) for l in p.read_text().splitlines()]
logs=Path('certificates')
grid=json.load(open('code/grid.json'))
def table(p,n):
    a=read(p)
    out={(r.get('bits',r.get('prec')),r['i']):r for r in a}
    check(len(a)==2*n and set(out)=={(b,i) for i in range(n) for b in (256,512)},p)
    return out
def numeric(row):
    return {k:v for k,v in row.items() if k not in ('host','rss','seconds')}
def same(t1,t2):
    check(t1.keys()==t2.keys(),'rows')
    for key in t1:
        check(numeric(t1[key])==numeric(t2[key]),key)
ref={}
for h in ('runC','runB','runA'):
    tables={}
    for name in ('balls','scatter','improved'):
        filename=h+'-'+name+'.jsonl'
        n=135 if name=='balls' else 132
        data=table(logs/filename,n)
        if h=='runC':
            ref[name]=data
        else: same(data,ref[name])
        print(h,name,len(data),'consistent numerical fields, RSS',max(r['rss'] for r in data.values()))
        tables[name]=data
    for b in (256,512):
        ctx.prec=b
        bound=arb(2)**(40-b)
        worst=D(0)
        for i in range(135):
            ball=tables['balls'][b,i]
            for k in ['endH','endI','transfer']+(['skew','orbit'] if i not in range(128,132) else []):
                val=arb(ball[k])
                check(val.contains(0) and abs(val)<bound,h,b,i,k)
                if k=='transfer': worst=max(worst,D(str(float(abs(val).upper()))))
            check(arb(ball['target']).overlaps(arb(ball['ratio'])),i)
            if i>=132: continue
            row=tables['improved'][b,i]
            check(row['tag']==grid[i][1],i)
            Tp,Tx,R=map(D,(row['Tph'],row['Tx'],row['ratio']))
            check(abs(arb(str(R))/arb(ball['ratio'])-1)<arb('1e-46'),i)
            check(abs(Tx/(Tp*R)-1-D(row['thermal']))<D('1e-46'),i)
            check(0<Tx<=1 and abs(D(row['thermal']))<D('1e-27') and abs(D(row['Jx']))<D('1e-27'),i)
            check((Tp<0 and R<0) if i in (128,129,131) else (Tp>0 and R>0),i)
            if i<128:
                check(Tp<=1 and D(row['wr'])>=1 and abs(Tp*D(row['wr'])-1)<D('1e-46'),i)
                check(all(arb(ball[k])>0 for k in ('N','W2_min','W2_gap_per_out2')),i)
                check(abs(D(row['flux']))<D('1e-27') and D(row['N'])>0 and D(row['cc'])>0,i)
        bad=[i for i in range(128) if max(abs(D(tables['scatter'][b,i][k])) for k in ('flux','thermal'))>=D('1e-27')]
        check(bad==([5,37,69,94,95,101,126,127] if b==256 else []),bad)
        print(h,b,'peak serialized transfer radius approx',worst,'scatter failures',bad)
        if h!='runC':continue
        for tag in ('K','R','B','E','m','axis'):
            group=[r for (bits,i),r in tables['improved'].items() if bits==b and (r['tag']==tag or (tag=='axis' and i<128))]
            for k in (['thermal','Jx'] if tag=='m' else ['thermal','flux','Jx']):
                peak,i=max((abs(D(r[k])),r['i']) for r in group)
                print(b,tag,len(group),k,'peak',peak,'row',i)
        print('min wr-1',min((D(tables['improved'][b,i]['wr'])-1,i) for i in range(128)))
        print('scatter peak thermal',max((abs(D(tables['scatter'][b,i]['thermal'])),i) for i in range(128)))
formal=logs
expected=[]
for mod in 'Source Angular Regular Limits Spectrum HalfLine Boundary'.split():
    s=Path('lean',mod+'.lean').read_text()
    ns=re.search(r'^namespace (\w+)',s,re.M)[1]
    names=re.findall(r'^theorem (\w+)',s,re.M)
    print(mod,len(names))
    expected.extend([ns+'.'+n for n in names])
axioms=(formal/'axioms.log').read_text().splitlines()
check(len(expected)==len(set(expected))==127,'count')
for name,line in zip(expected,axioms,strict=True):
    check(line==f"'{name}' depends on axioms: [propext, Classical.choice, Quot.sound]",line)
print('127/127 unique and exact standard axiom lists')
for base,ctrl,bad,spans,num in [('Mutants','controls','mutants','lean/Mutants.json',40),('RBad','RGood','RBad','lean/RBad.json',13)]:
    check(not (formal/(ctrl+'.log')).read_bytes(),ctrl)
    msgs=read(formal/(bad+'.log'))
    errors=[m for m in msgs if m['severity']=='error']
    spans=json.load(open(spans))
    check(len(spans)==num,base)
    seen=set()
    for name,start,end,old,new in spans:
        ids=[j for j,m in enumerate(errors) if start<=m['pos']['line']<=end]
        check(ids and not seen.intersection(ids),name)
        seen.update(ids)
        for j in ids:
            m=errors[j]
            check(m['fileName']==base+'.lean' and not re.search('timeout|unknown identifier|unexpected token|maximum recursion|failed to synthesize',m['data'],re.I),m)
        print(base,name,len(ids),errors[ids[0]]['data'].splitlines()[0][:95])
    check(len(seen)==len(errors),base)
    print(base,len(spans),'rejected and',dict(Counter(m['severity'] for m in msgs)))
print('PASS')
