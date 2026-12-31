"""Audit only text records after the builds. No product file is an input."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import re,sys,hashlib,csv
from math import isqrt
from pathlib import Path
from decimal import Decimal as D
def read(p):
    return Path(p).read_text()
def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
limits=read('src2/budget.hpp')
def ceilings(key):
    values=list(map(int,re.search(key+r'\[20\]=\{([0-9,]+)\}',limits)[1].split(',')))
    assert len(values)==20
    return values
ci,ck=ceilings('ci'),ceilings('ck')
lean=read('lean/Assembly.lean')
extra=Path('lean/Runs.lean').exists()
for name in 'KerrCap SignedBounds Window KerrLift Finite Assembly Axioms Control Reject Bridge'.split()+(['Runs','PrintRuns'] if extra else []):
    assert digest(f'lean/{name}.lean')+'  '+name+'.lean' in read(f'logs/kernel/{name}.log')
if extra:
    declarations=set()
    for m in ['Bridge','Runs','PrintRuns']:
        s=read(f'lean/{m}.lean')
        assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',s)
        output=read(f'logs/kernel/{m}.log')
        assert 'accepted '+m in output.splitlines() and 'error:' not in output
        assert re.search(r'^Lean \(version 4\.37\.1,',output,re.M)
        declarations.update(m+'.'+n for n in re.findall(r'^theorem (\w+)',s,re.M))
    lines=re.findall(r"^'([^']+)' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)", read('logs/kernel/PrintRuns.log'),re.M)
    assert len(lines)==len(declarations)==15 and declarations==set(n for n,v in lines)
    for n,v in lines:assert set(v.split(', '))<={'','propext','Classical.choice','Quot.sound'}
    print(len(declarations),'additional proof declarations with standard axiom sets')
    for kind in ['Positive','Negative']:
        label='Ledger'+kind
        out=read(f'logs/kernel/{label}.log')
        assert digest(f'lean/{label}.lean')+'  '+label+'.lean' in out
        assert 'version 4.37.1' in out
        if kind=='Positive':assert 'accepted LedgerPositive' in out
        else:
            assert re.findall('^LedgerNegative.lean:([4-9]):[0-9]+: error: Tactic .decide. proved',out,re.M)==list('456789')
            assert out.count('is false')==6
    print('6 ledger pairs with kernel decisions')
r={}
for chart,N,beg,end,charge in [('direct',52,0,3600,700000),('far',10,0,100,20000000),('mid',22,100,530,12500000)]:
    lt=re.search('def '+chart+r'Rows .*? := \[(.*?)\]',lean,re.S)[1]
    entries=re.findall(r'\((\d+),(\d+),(\d+),(\d+)\)',lt)
    assert len(entries)==N
    at=beg
    for tup in entries:
        x,y,v,c=map(int,tup)
        assert at==x<y and c==charge and v>c
        net=v-c
        if chart=='direct':
            scaled=isqrt(net**2*(10**6+x*x)**3)//10**9
        else:
            assert net>=86000000
            scaled=net
        assert scaled>=39000000
        r[(int(chart!='direct'),x,y)]=(v,c,scaled,chart)
        at=y
    assert at==end
assert len(r)==84
assert '56/10^4 - 3/10^6' in lean
Q=Path('result');Q.mkdir(exist_ok=True)
runs={};ledger={};products={};versions={};spent=[]
hosts=['alphaBox','betaBox','gammaBox']
if len(sys.argv)>1:
    assert sys.argv[1:] in [['alphaBox'],['alphaBox','betaBox']]
    hosts=sys.argv[1:]
def ball(x):
    m=re.fullmatch(r'\[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',x)
    return D(m[1])-D(m[2]),D(m[1])+D(m[2])
for host in hosts:
    base=Path('logs',host)
    assert all('COMPLETE' in (base/(k+'.log')).read_text() for k in ('fresh','rows','extra','recheck'))
    for i in ('inputs','rowinputs','extra.inputs'):
        for line in (base/'out'/i).read_text().splitlines():
            sha,f=line.split()
            p=Path(f)
            if i=='inputs' and Path('baseline/fresh',f).exists():p=Path('baseline/fresh',f)
            if i=='rowinputs' and host=='alphaBox' and Path('baseline',f).exists():p=Path('baseline',f)
            assert sha==digest(p),(host,i,sha,p,digest(p))
    for b in (256,512):
        ident=host+str(b)
        def get(op):
            return (base/'out'/(str(b)+'.'+op)).read_text()
        data={}
        for op,required in (
            ('nodes','count 604800 worst w radius'),('grid','closed boxes 11980800'),
            ('fark','; 11616 boxes'),('angular','1300 angular slabs'),
            ('finite_angular','1300 angular slabs'),('outer',' PASS'),
            ('iv','improved 1 cells 320'),('finite_cover','rows done 84'),
            ('tail','undecided by chart A 0 B1 0 B2 0'),('tailK','diff1'),
            ('ellipse','order 210'),('k2','ceiling 545'),('farm.9','admissible boxes 9224'),
            ('farm.20','admissible boxes 8887'),('overlap.0','corrected overlap part 0'),
            ('overlap.1','corrected overlap part 1')):
            t=get(op)
            assert required in t and 'FAILED' not in t and ' FAIL' not in t,(ident,op)
            m=re.match('FLINT (\\S+) bits '+str(b)+' workers 2',t)
            assert m and versions.setdefault(ident,m[1])==m[1],(ident,op)
            data[op]=t
        for op,mark,lim in [('farm.9','minimum rate ','.30303'),('farm.20','minimum rate ','.65894'),('overlap.0','minimum rate all tau ','.34646'),('overlap.1','minimum rate all tau ','.06693')]:
            assert ball(re.search(re.escape(mark)+r'(\[.*?\])',data[op])[1])[0] > D(lim)
        assert 'two envelopes plus .00014 [0.03566' in (base/'jump'/f'{b}.check').read_text()
        if host!='alphaBox':
            assert get('exterior').startswith('bits '+str(b)) and get('exterior').rstrip().endswith('PASS')
            assert '182 checked declarations' in (base/'out/lean_check').read_text()
        else:
            assert 'PASS all 64 strips' in get('sphere')
            assert 'zero deformation overlaps 420 of 420' in get('check_node')
            assert 'basic allowance failures 779, reinforced failures 777' in get('matching')
        cells=list(re.findall(r'^(\d+) (-?\d+) \[',data['iv'],re.M))
        assert [(int(i),int(j)) for i,j in cells]==[(i,j) for i in range(16) for j in range(-6,14)]
        iv=[s for s in data['iv'].splitlines() if re.match(r'^\d+ ',s)]
        assert len(iv)==320
        for line,(_,j) in zip(iv,cells):
            val=ball(re.fullmatch(r'\d+ -?\d+ \[.*?\] (\[.*?\])',line)[1])
            assert 0<val[0]<=val[1]<ci[int(j)+6],(ident,line)
        cert=re.findall(r'^cert (-?\d+) points (\d+) .*? C (\[.*?\]) ceiling (\d+) absolute (\[.*?\]) PASS$',data['k2'],re.M)
        assert [int(a[0]) for a in cert]==list(range(-6,14))
        tab=[x.split('|') for x in read('RADIAL.md').splitlines() if x.startswith('| ')][1:]
        assert len(tab)==len(cert)
        for (j,n,linear,ceil,absolute),v in zip(cert,tab):
            assert int(v[1].strip().replace('−','-'))==int(j) and int(v[4])==int(ceil)
            assert int(ceil)==ck[int(j)+6]
            assert ball(linear)[1]<D(v[3])<D(v[2])<D(ceil),(ident,j,v,linear)
            assert ball(absolute)[1]<D('4e-11')
        records=[list(map(int,s)) for s in re.findall(r'^row14 ([01]) (\d+) (\d+) (\d+)$',data['finite_cover'],re.M)]
        a={tuple(key):v for *key,v in records}
        assert len(records)==len(a)==84 and a.keys()==r.keys()
        for key,(v,_,_,_) in r.items():
            assert a[key]>=v*10000,(ident,key,v,a[key])
            if ident=='alphaBox256':assert a[key]//10**8==v//10000
        runs[ident]=a
        out=[s for s in data['outer'].splitlines() if s.startswith('net14 ')]
        assert len(out)==1
        g,*costs,z=map(int,out[0].split()[1:])
        assert len(costs)==4 and min(costs)>=0
        assert 0<=z-(g-sum(costs))<=5 and g-sum(costs)>=560000000000
        ledger[ident]=[g,*costs,z,g-sum(costs)]
        if extra:
            source=read('lean/Runs.lean').split('def '+ident+' : Run := {',1)[1].split('}',1)[0]
            pairs=re.findall(r'\((\d+),(\d+),(\d+)\)',source)
            assert [tuple(map(int,t)) for t in pairs]==[(x,y,a[(k,x,y)]) for k,x,y in sorted(a)]
            assert list(map(int,re.findall(r':= (\d+)',source)))==[g,*costs,z]
        p={}
        for line in (get('products')+get('finiteproducts')).splitlines():
            sha,f=line.split()
            assert f.endswith(str(b)) and len(sha)==64
            p[f[:-3]]=sha
        assert set(p)=={'nodes','grid','ratesK','angular','finite'}
        products[ident]=p
        print(ident,'FLINT',versions[ident],len(a),'rows pass, outer ledger',g-sum(costs),'K2 samples',sum(int(j[1]) for j in cert))
fields=['nodes','grid','ratesK','angular','finite']
with (Q/'products.csv').open('w') as f:
    writer=csv.writer(f,lineterminator='\n');writer.writerow(['build','FLINT']+fields)
    for k,p in products.items():writer.writerow([k,versions[k]]+[p[a] for a in fields])
with (Q/'rows.csv').open('w') as f:
    writer=csv.writer(f,lineterminator='\n');writer.writerow(['chart','lo1000','hi1000',*[k+'_14' for k in runs],'lean_bound10','charge10','weighted_net10'])
    for j,(v,c,w,z) in r.items(): writer.writerow([z,*j[1:],*[a[j] for a in runs.values()],v,c,w])
def fmt(x,n):
    return f'{x//10**n}.{x%10**n:0{n}}'
def delta(j):
    a=[t[j] for t in runs.values()]
    return max(a)-min(a)
gap=max(map(delta,r))
print('largest raw integer spread',gap,'units 1e-14')
for field in fields:print('distinct',field,len(set(p[field] for p in products.values())))
if len(hosts)<3:sys.exit(0)
assert len(runs)==6 and extra
with (Q/'COVER_TABLE.md').open('w') as f:
    def line(s=''):print(s,file=f)
    line('# Finite cover for the cap at 10⁻⁸\n')
    line('All 504 lower integers dominate their corresponding [Lean input](lean/Assembly.lean). The largest difference across the six raw values for a row is '+fmt(gap,14)+'. [Full CSV](data/rows.csv) gives every unrounded integer and [product digests](data/products.csv) identify each build. The comparisons use integers throughout.\n')
    line('## Regional minima\n')
    line('| Region | Rows | Lowest weighted net | Row in thousandths |')
    line('|---|---:|---:|---|')
    for ch in ['direct','mid','far']:
        group=[(w,j) for j,(v,c,w,z) in r.items() if z==ch];w,(_,x,y)=min(group)
        line(f'| {ch} | {len(group)} | {fmt(w,10)} | {x}–{y} |')
    line('| outer | separate | 0.0055970000 | ξ ≥ 10⁶ |')
    line('\nFor direct rows the variable is ξ and the input bounds a⁶C. For the translated rows the variable is 1/√ξ and the input bounds ξ³a⁶C. Divide each listed endpoint by 1000. Physical use of the first far cell stops at ξ = 10⁶. The outer region includes the pole.\n')
    line('## Outer ledger\n')
    line('Every entry is in units of 10⁻¹⁴. Gain is rounded down and each loss up. The last column subtracts the four rounded charges from the rounded gain. It is at least 0.0056 in physical units in every run. Deduct 0.000003 after this rounding. See the paper for the charge definitions.\n')
    line('| Build | Gain | Low band | High bands | Thermal | Tail | Direct net floor | Ledger net |')
    line('|---|---:|---:|---:|---:|---:|---:|---:|')
    for k,v in ledger.items():line('| '+k+' | '+' | '.join(map(str,v))+' |')
    line('\n## Individual lower bounds\n')
    line('Minimum and maximum are the extremes of the six raw floors in units of 10⁻¹⁴. The input is the alphaBox 256 floor truncated to six decimals before comparison. The net includes the charge and the direct weight \\( (1+ξ^2)^{3/2} \\) at the left endpoint, rounded down to ten decimals by integer square root. The translated multiplier is bounded below by one.\n')
    line('| Chart | Left | Right | Min raw | Max raw | Input | Charge | Weighted net |')
    line('|---|---:|---:|---:|---:|---:|---:|---:|')
    for j,(v,c,w,ch) in r.items():
        a=[t[j] for t in runs.values()]
        line(f'| {ch} | {j[1]} | {j[2]} | {min(a)} | {max(a)} | {fmt(v//10000,6)} | {fmt(c//10000,6)} | {fmt(w,10)} |')
print('PASS 504 row comparisons, 6 separate outer ledgers, all checked propagation cells and product manifests')

for name in ['rows.csv','products.csv']:
    assert digest(Q/name)==digest(Path('data')/name)
assert digest(Q/'COVER_TABLE.md')==digest('COVER_TABLE.md')
