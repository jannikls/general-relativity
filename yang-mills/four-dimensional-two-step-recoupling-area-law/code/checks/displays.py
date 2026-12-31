"""Verify the display arithmetic and inventory every pdftotext -raw digit token.
Usage from archive root: python3 checks/displays.py read.txt manuscript.tex manuscript.bbl
"""
import ast, csv, re, sys, collections
from pathlib import Path
from decimal import Decimal as D, ROUND_CEILING as UP, ROUND_FLOOR as DOWN, ROUND_HALF_EVEN as NEAR, getcontext
if not __debug__: raise SystemExit("Use assertions")
getcontext().prec=60
def read(f): return Path(f).read_text(encoding="utf-8")
raw,tex,bbl=map(read,sys.argv[1:])
token=re.compile(r'[0-9]+(?:\.[0-9]+)*')
flat=lambda x:re.sub(r'\s','',x).replace('−','-')
compact=flat(raw)
seen={}
def add(src,*xs):
    for x in xs: seen.setdefault(str(x).lstrip('-'),src)
def require(src,*xs):
    for x in xs:
        assert flat(str(x)) in compact,(src,x)
        add(src,x)
def fmt(x,n=12,d=NEAR):return format(D(x).quantize(D(1).scaleb(-n),rounding=d),'f')
def units(i,n=12):return fmt(D(i).scaleb(-n),n)
def book(i):return units(i,6).rstrip('0').rstrip('.') or '0'
def table(src,row):
    line=' '.join(map(str,row))
    assert flat(line) in compact,(src,line)
    add(src,*token.findall(line))
def records(path,pat):return re.findall('^'+pat+'$',read(path),re.M)
def nums(path,pat):return [tuple(map(int,t)) for t in records(path,pat)]
def block(path,name=''):
    s=read(path)
    return [tuple(map(int,q)) for t in re.findall(r'theorem '+name+r'\w* : cover \d+ \d+ \d+ \[([^\]]*)\]',s) for q in re.findall(r'\((\d+),\s*(\d+),\s*(\d+)\)',t)]
def rows(path):
    a=nums(path,r'(?:cell 2|add|reject) (\d+) (\d+) (\d+)')
    assert a and a[:len(a)//2]==a[len(a)//2:],path
    return a[:len(a)//2]
def run(path,a,i,j,count=None,cap=None):
    assert a and a[0][0]==i and a[-1][1]==j and (count is None or len(a)==count),(path,len(a),a[:1],a[-1:])
    assert all(x<y and (k==0 or a[k-1][1]==x) for k,(x,y,z) in enumerate(a))
    top=max(a,key=lambda q:q[2])
    if cap is None:cap=top[2]
    assert top[2]<=cap<=54300000000
    require(path,book(i),book(j),units(cap).rstrip('0') if cap==44500000000 else units(cap))
    add(path,len(a),units(i,6),units(j,6))
    return top
p='prefix/InitialGrid.lean'
a=block(p,'grid_2_')
run(p,[q for q in a if q[1]<=850000],0,850000,21,44500000000)
run(p,[q for q in a if q[0]>=850000],850000,951000,404)
p='prefix/VertexGrid.lean'
run(p,block(p,'grid_4_'),0,2384100,245)
limit=54300000000
require('A/lean/Extra.lean',limit,units(limit).rstrip('0'))
for g,i,j,k,na,nb in [(2,951000,1016000,1025049,305,92),(3,2384100,2385391,2409227,72,31)]:
    path='B/logs/nodeA.'+('two' if g==2 else 'three')
    pp='A/logs/nodeA.'+('su2' if g==2 else 'refined')
    b=rows(path)
    if g==2:assert len(b)==1540
    before=[q for q in b if i<=q[0]<q[1]<=j and q[2]<=limit]
    run(path,before,i,j)
    assert before[-nb:]==[q for q in block('B/lean/Extra.lean') if i<=q[0]<q[1]<=j and q[2]<=limit]
    first=next(q for q in b if q[0]==j)
    assert first[2]>limit
    require(path,units(first[2]),book(before[-nb][0]))
    a=rows(pp)
    assert all(rows(pp.replace('nodeA','node'+c))==a for c in 'BC')
    accepted=[q for q in a if j<=q[0]<q[1]<=k and q[2]<=limit]
    assert accepted==[q for q in block('A/lean/Extra.lean') if j<=q[0]<q[1]<=k and q[2]<=limit]
    x,y,v=run(pp,accepted,j,k,na)
    z=next(q for q in a if q[0]==k)
    assert z[1]==k+1 and z[2]>limit
    require(pp,units(x,6),units(y,6),units(accepted[-1][2]),units(z[1],6),units(z[2]),units(limit-v,5))
    add(path,len(b),nb)
su='A/logs/nodeA.su2'
for x,y,z in set(nums(su,'aux (\\d+) (\\d+) (\\d+)')):
    require(su,units(x,2),units(z))
    if x==105: require(su,units(y))
for x,i,b,c in set(nums(su,r'gain (\d+) (\d+) (\d+) (\d+)')):
    require(su,units(x//1000,3))
    if x==1024000:table(su,[i,b,c])
require(su,units(records(su,r'second (\d+)')[0]))
def probe(p):return {x:(old,c) for x,old,c in nums(p,r'probe (\d+) old (\d+) .* cost (\d+)')}
x1=probe('A/logs/nodeA.three')
x2=probe('A/logs/nodeA.refined')
assert len(x1)==len(x2)==3
for x,(old,c) in x1.items():
    assert x2[x][0]==old
    table('A/logs/nodeA.three + refined',[units(x,6),units(old),units(c),units(x2[x][1])])
    add('A/logs/nodeA.three',book(x))
p='A/logs/nodeA.lift'
rad=dict(nums(p,r'radius (\d+) (\d+)'))
ind={i:z for i,n,z in nums('evidence/schedule.log',r'radius (\d+) (\d+) (\d+)')}
assert rad==ind and len(rad)==12
for i in range(2,8):table(p,[i,rad[i],i+6,rad[i+6]])
require(p,units(rad[13]))
ev='evidence/independent.log'
def balls(t):return [D(x) for x in re.findall(r'\[(-?\d+\.\d+(?:e-?\d+)?) \+/-',t)]
def line(p,key):return next(l for l in read(p).splitlines() if l.startswith(key))
schedule='evidence/schedule.log'
c,m=balls(line(schedule,'terminal '))
require(schedule,fmt(c,14,DOWN),fmt(m,20,DOWN),fmt(m,13,DOWN))
for g,rate,s in set(nums(p,r'rate (\d+) (\d+) (\d+)')):
    a=balls(line(ev,'area'+str(g)))[0]
    assert units(rate)==fmt(m,12,DOWN) and units(s)==fmt(a,12,DOWN) and m>D('.006')
    require(ev,units(s),fmt(a,21,DOWN),'0.006')
    if g==3:require(ev,fmt((a-D(units(s)))*10**14,2))
for k in range(1,8):
    n,h=1024*2**k,2400*4**k
    row=[k,n,h]
    for g in (2,3):
        l=line(ev,'flux %d %d %d %d '%(g,k,n,h))
        v=balls(l)[0]+D(l.split('+/- ')[1].split(']')[0])
        row.append(fmt(v.scaleb(-v.adjusted()),3,UP)+'×10'+str(v.adjusted()))
    table(ev,row)
q={}
for g in (2,3):
    r={int(a):D(b) for a,b in records(ev,str(g)+r' (\d+) \[([\d.e-]+) .*')}
    assert set(r)==set(range(2,25)) and max(r,key=r.get)==3 and max(r.values())<D('.795')
    require(ev,fmt(r[3],7))
    ls=balls(line(ev,'group '+str(g)+' t,'))
    if g==2:ls.insert(1,D(1))
    q[g]=ls+[r[i] for i in [2,3,4]]+balls([t for t in read(ev).splitlines() if t.startswith('gamma, J')][g-2])
    require(ev,fmt(q[g][-2],3,DOWN))
for i,(v,w) in enumerate(zip(q[2],q[3],strict=True)):
    table(ev,[fmt(v) if v!=1 else '1',fmt(w)])
for value in q[3][:2]:require(ev,fmt(value,6,UP))
for key,n,d in [('KP ',12,NEAR),('FP ',12,NEAR),('large trigger',14,DOWN),('recovery2',17,DOWN)]:
    require(ev,fmt(balls(line(ev,key))[0],n,d))
p='evidence/activation.log'
for k,n in [('min moments',17),('mean and square',12)]:
    for x in balls(line(p,k)):require(p,fmt(x,n))
p='B/logs/rejections.log'
for l in read(p).splitlines():
    if l.startswith('L 3 ratio') and balls(l)[0]>1:require(p,fmt(balls(l)[0],8))
require(p,fmt(balls(line(p,'derivative'))[0]),fmt(balls(line(p,'side ceiling'))[0],6,UP))

# Integrals are descriptive. Compare signs, pooled errors and both sets of starts.
p='evidence/scan.log'
runs=[]
for s in read(p).splitlines():
    if s.startswith('jobs '):
        runs.append({})
        require(p,*token.findall(s))
    if 'leave-one-out range' in s:
        k=tuple(map(int,s.split()[:3]))
        runs[-1][k]=list(map(D,s.split(' range ')[1].split()))
assert len(runs)==2
diag=list(csv.DictReader(open('B/data/diagnostics.csv')))
ss=list(csv.DictReader(open('B/data/scan.summary')))
assert len(diag)==len(ss)==113
grids=ast.literal_eval(next(e.value for e in ast.parse(read('B/analyze.py')).body if isinstance(e,ast.Assign) and e.targets[0].id=='grids'))
def key(r):return int(r['N']),int(r['d']),int(D(r['beta'])*10000)
def clean(y):return format(y.normalize(),'f') if y!=int(y) else fmt(y,1)
coarse=[]; trap=[]
for g,d,left,right in [(2,4,21500,22500),(3,4,54000,56000),(1,4,9500,9750),(2,5,15750,16000)]:
    sel=[r for r in ss if key(r)[:2]==(g,d)]
    row=[]
    for a,b,n in grids[g,d]:
        row.append('('+clean(D(b)/10000)+','+clean(D(b-a)/n/10000)+')')
    table('B/analyze.py',[','.join(row),len(sel)])
    row=[fmt(D(left)/10000,3)+','+fmt(D(right)/10000,3)]
    for j,u in enumerate(runs):
        for x in [left,right]:
            val,se=u[g,d,x][:2]
            assert (val>0)==(x==left) and se>0
            if j==0:
                v=next(r for r in sel if key(r)[2]==x)
                assert [fmt(D(v[z]),3) for z in ('delta','seDelta')]==[fmt(t,3) for t in (val,se)]
            row.append(fmt(val,3)+'±'+fmt(se,3))
    table(p,row)
    def drift(src,col):
        return fmt(max(abs(D(r[col])-D(r['delta'])) for r in src if key(r)[:2]==(g,d)),3,UP)
    coarse.append(drift(diag,'coarse'))
    trap.append(drift(ss,'trapezoidDelta'))
table('B/data/diagnostics.csv',[','.join(coarse)])
table('B/data/scan.summary',[','.join(trap)])
assert '[9250] [9750]' in read(p)
require(p,fmt(runs[1][1,4,9500][8],6),units(925,3))
for j,g,d,b in [(0,2,5,20000),(1,2,5,20000),(0,3,4,60000)]:
    require(p,*(fmt(y,3) for y in runs[j][g,d,b][3:5]))
require('B/data/scan.summary',ss[0]['delta'])
require('checks/changes.py','999')
# Arithmetic and inventory.
p='evidence/inventory.txt'
counts=[int(i) for path,i,j in records(p,r'TOTAL (\S+/SHA256SUMS) (\d+) (\d+)') if i==j]
assert len(counts)==8
require(p,*counts,sum(counts[:2]),sum(counts[2:]))
require('A/lean/Extra.lean',len(block('A/lean/Extra.lean')))
p='evidence/declarations.txt'
decl=nums(p,r'[AB] total (\d+) axiom-free (\d+) shared (\d+)')
assert len(decl)==2
total=sum(t[0] for t in decl)
require(p,total,total-decl[1][2],decl[1][2],*[q[0] for q in decl],read(p).count('control passed,'))
require('evidence/live.log',re.search(r'Lean \(version ([\d.]+),',read('evidence/live.log'))[1])
for p,xs in [('A/logs/exact',[3129731136,6014130444]),('evidence/prefix.log',[9916,45560,208283,404,440]),('evidence/racah.log',[897594,10068]),('evidence/drift.log',[414])]:
    assert all(str(t) in read(p) for t in xs)
    require(p,*xs)
require('evidence/stress.log',sum(int(n) for n in records('evidence/stress.log',r'\d+ \w+ extended precision half-padded gaps \(units 1e-14\) (\d+) \d+ \d+')))
require('evidence/drift.log',fmt(max(map(D,re.findall(r'maxabs ([\de.+-]+)',read('evidence/drift.log'))))*10**14,2))
r=D(3**14)/D(2**53-3**14)
require('serial roundoff upper bound',fmt(r*10**10,2,UP))
require('closed chains',3**10)
assert D('.185')**2>D('.034') and D('1.04')/2*12/121<D('.052')
assert D(98)/1000+D(100)/100000==D('.099') and D('.795')/D('.995')<D('.80')
assert D(2)-D('1.034')==D('.966')
assert D('0.966')**4>0 and D('1.04')*2==D('2.08')
add('algebraic bounds in text','0.966','0.034','0.099','1.04','2.08','0.052','0.995')
# Exact control parameters and notation. A citation or a plot tick has no interval meaning.
for p in ['B/logs/nodeA.arb','B/logs/rejections.log']:
    for s in read(p).splitlines():
        if s.startswith('beta ['):require(p,fmt(balls(s)[0],3))
p='A/src/su2.cpp'
for i in [690,360]:
    assert f'q({i},1000)' in read(p)
    require(p,units(i,3))
assert '54,368,6423,74712' in read(p)
table(p,['54,368,6423,74712'])
for p,t in [('A/src/lift.cpp',100000),('A/RECOUPLING_RECORD_SU2.md',20000)]:
    assert str(t) in read(p)
    require(p,t)

for f in ['A/src/su2.cpp','B/src/check.cpp','A/src/lift.cpp','checks/independent.py','checks/activation.py','checks/lift.py','A/SCOPE.md','B/SCOPE.md']:
    ts=re.findall(r'(?<![\d.])(?:\d+)?\.\d+',read(f))
    for t in ts:
        add(f+' parameter',t if t[0]!='.' else '0'+t)
for t in ('0.2','0.4','0.6','0.8','1.4','1.8','2.2','2.6','4.5','5.5','0.9','1.1','1.2','1.3','1.55','1.7','1.85','350','280','210','140','70'):
    assert t.lstrip('0') in read('checks/figures.py')
    add('checks/figures.py tick',t)
bibset=set(token.findall(bbl))
srcset=set(token.findall(tex.split(r'\begin{document}')[1]))
for t in ('1.2','1.4','1.6','0.0513'):
    assert t in srcset
    add('cited comparison in Sec. II',t)
for t in token.findall(bbl): add('bibliography',t)
for t in srcset:
    if t.isdigit() and int(t)<=2500:add('formula or count in TeX',t)
for m in re.finditer(r'(\d+)\^\{?(\d+)',tex):
    add('superscript '+m[1]+'^'+m[2],m[1]+m[2])
nc=bbl.count(r'\bibitem{')
for n in range(1,nc+1):add('numbered reference',n)
missing=set(token.findall(raw))-set(seen)
if missing:
    for x in sorted(missing):
        print(x,[s[:105] for s in raw.splitlines() if x in token.findall(s)][:2],file=sys.stderr)
    raise SystemExit('unmatched '+str(len(missing)))

for tag in ['2 1025049 ','3 2400000 ']:
    v=balls(line('evidence/disks.log',tag))[-1].scaleb(12)
    lo,hi=fmt(v,0,DOWN),fmt(v,0,UP)
    table('evidence/disks.log',['['+lo+','+hi+']'])
    seen[lo.lstrip('-')]='evidence/disks.log'
# Keep equation, page and citation indices separate even when digits coincide with data.
pages=raw.split('\f')
if not pages[-1].strip():pages.pop()
ref=False
count=0
rows_out=['index\tpage\tline\tcolumn\tdigits\tevidence_or_role']
refn=0
for page,s in enumerate(pages,1):
    for ln,t in enumerate(s.split('\n'),1):
        if t.startswith('[1] K. G. Wilson,'):ref=True
        for m in token.finditer(t):
            x=m[0]
            role=seen[x]
            if page==1 and 'December' in t:role='publication date'
            elif ln==1 and page>1 and x==str(page): role='page number'
            elif ref:
                if t.startswith('['+x+']') and m.start()==1:
                    refn+=1
                    assert int(x)==refn
                    role='reference number'
                else:
                    assert x in bibset,(x,t)
                    role='bibliography'
            elif re.search(r'\([IVX]+\.$',t[:m.start()]):role='equation number'
            elif t[:m.start()].endswith('[') and t[m.end():].startswith(']') and x.isdigit() and int(x)<=nc:
                role='citation number'
            elif t.startswith(('4D ','5D ')) and '±' in t and '.' in x:role='evidence/scan.log'
            elif x.isdigit() and int(x)<=44 and (not role.startswith('superscript')):
                role='index, count, formula or label'
            elif x.isdigit() and role=='bibliography' and x in srcset:role='formula or count in TeX'
            elif x in ('1.2','1.4','1.6','0.0513','1.8') and page<=5:role='cited comparison in Sec. II'
            count+=1
            rows_out.append('\t'.join(map(str,[count,page,ln,m.start()+1,x,role])))
assert count==len(token.findall(raw)) and refn==nc
ledger='\n'.join(rows_out)+'\n'
target=Path('evidence/numbers.tsv')
if target.exists():
    assert ledger==target.read_text(),'Extraction differs from the published ledger'
print(ledger,end='')
print('PASS',count,'tokens,',len(set(token.findall(raw))),'distinct,',len(pages),'pages,',refn,'references, 0 unmatched',file=sys.stderr)
