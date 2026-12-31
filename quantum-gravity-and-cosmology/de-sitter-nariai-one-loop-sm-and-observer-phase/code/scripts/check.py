"""Cross-check decimal endpoints exactly. No dependence on compare.py."""
from fractions import Fraction as Q
from pathlib import Path
import re
def require(test,reason):
    if not test: raise RuntimeError(reason)
def parse(data,prefix):
    vals={}
    for line in data.splitlines():
        if line.startswith(prefix+' '):
            k,num,rad=re.fullmatch(re.escape(prefix)+r' (\S+) \[([^ ]+) \+/- (\S+)\]',line).groups()
            n,r=Q(num),Q(rad)
            require(k not in vals and 0<r<Q('1e-46'),line)
            vals[k]=(n-r,n+r)
    return vals
def rounded(x,places):
    # prove strict interior of a single rounding cell
    s=10**places
    n=(x*s+Q(1,2))//1
    require(abs(x*s-n)<Q(1,2),'tie')
    return ('-' if n<0 else '')+str(abs(n)//s)+'.'+str(abs(n)%s).zfill(places)
def compare(tables):
    keys=set(tables[0])
    require(len(keys)==79 and all(set(t)==keys for t in tables),'labels')
    for k in sorted(keys):
        left,right=zip(*(table[k] for table in tables))
        require(max(left)<=min(right),'no common point '+k)
        require(rounded(min(left),42)==rounded(max(right),42),'ambiguous '+k)
        require(rounded(max(left),55)==rounded(min(right),55),'intersection too wide '+k)
        print('MATCH',k,rounded(max(left),42),rounded(max(left),55))
    print('PASS 79 with',len(tables),'intervals per tag')
# Conformal anomalies with int(C^2)/32pi^2 = chi-2v. Gravity from
# the Einstein-space integrated divergence on N minus S.
W=Q(8,3); E=2
def delta(a,c): return 2*(c*W-a*E)
v=delta(Q(31,180),Q(1,10))
f=delta(Q(11,720),Q(1,40))
h=delta(Q(1,360),Q(1,120))
g=Q(53,45)*2*E-Q(58,5)*Q(3,2)*Q(-1,3)
models={'G':(0,0,0),'GV':(1,0,0),'GV1':(1,1,0),'GV3':(1,3,0),'SM':(12,45,4)}
exact={k:2+(g+i*v+j*f+l*h)/2 for k,(i,j,l) in models.items()}
exact['increment']=exact['SM']-exact['G']
print('Exact from integrated local terms',g,v,f,h,exact)
tables=[parse(p.read_text(),'BALL') for p in sorted(Path('certificates').glob('*-*.log'))]
require(len(tables)==6,'six replays')
tables.extend(parse(p.read_text(),'BALL') for p in sorted(Path('reference').glob('*-*.log')))
require(len(tables)==12,'original evidence')
sources=[]
for machine in ('gamma','alpha'):
    raw=Path('certificates/cpp-'+machine+'.txt').read_text()
    runs=re.findall(r'^RUN (\w+) (\d+)\n(.*?)^DONE 79$',raw,re.M|re.S)
    require([(a,b) for a,b,_ in runs]==[(m,b) for m in ['Release','sanitized'] for b in ['256','512']],machine)
    for mode,b,data in runs:
        require(re.match(r'FLINT \S+ prec '+b+r' threads 1\n',data),mode)
        sources.append(data)
vw=[]
for segment in Path('reference/volkov.log').read_text().split('bits ')[1:]:
    vw.append(parse(segment,'BALL'))
require(len(vw)==2,'Volkov comparisons')
for data in sources:
    tables.append(parse(data,'INDEPENDENT'))
    power=parse(data,'POWER')
    require(set(power)==set(exact),'powers')
    for name,p in exact.items():
        a,b=power[name]
        require(a<=p<=b,name)
    vdata=parse(data,'VW')
    vw.append({k:vdata[j] for k,j in [('A36.first','A36a'),('A36.second','A36b'),('A51','A51')]})
for k in ('A36.first','A36.second','A51'):
    a,b=zip(*(t[k] for t in vw))
    require(max(a)<=min(b) and rounded(min(a),42)==rounded(max(b),42),k)
    print('VW',k,rounded(max(a),42))
expected={w[1]:w[2] for line in Path('certificates/rounding.txt').read_text().splitlines()
          if (w:=line.split())[0]=='MATCH'}
require(set(expected)==set(tables[0]),'rounding keys')
for k,(a,b) in tables[0].items():
    require(rounded(a,42)==expected[k],k)
compare(tables)
