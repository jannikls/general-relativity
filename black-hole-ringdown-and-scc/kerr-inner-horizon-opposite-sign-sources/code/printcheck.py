"""Reconcile pdftotext -raw tokens with the interval calculations and other sources.
Run from the archive root after check.sh. Input is a PDF or UTF-8 raw extraction.
"""
import re,sys,subprocess
from pathlib import Path
from collections import Counter
from certify import Q,I,read,balls,error,spins,xa,xb,left,right
assert __debug__
path=Path(sys.argv[1])
raw=(subprocess.check_output(['pdftotext','-raw',str(path),'-']).decode() if path.suffix=='.pdf' else path.read_text())
raw=raw.replace('−','-')
rx=re.compile(r'[0-9]+(?:\.[0-9]+)?')
interval=re.compile(r'\[(-?\d+\.\d+),\s*(-?\d+\.\d+)\]')
def box(x):return I(Q(x[0]),Q(x[1]))
def encloses(printed,certified):
    assert printed.lo<=certified.lo<=certified.hi<=printed.hi,(printed,certified)
def records(log,beg):
    return [s for s in read(log).splitlines() if s.startswith(beg)]
def one(log,beg):
    data=records(log,beg)
    assert len(data)==1,(log,beg)
    return data[0]
def need(s):
    assert s in raw,s
def getrow(p):
    rows=[l for l in raw.splitlines() if l.startswith(p)]
    assert len(rows)==1,(p,rows)
    return rows[0]
def ibox(x,n):
    return x.show(n).replace(' ','')
def results(s):
    return list(map(box,interval.findall(s)))
def exactrow(prefix,expect):
    r=getrow(prefix)
    assert results(r)==expect,(r,expect)
    return r
codes={}
def register(s,key):
    for tok in rx.findall(s):
        if '.' in tok:codes[tok]=key
def pair(a,b):return I(a.lo,b.hi)
d={}
for n in ('alternate','alt-left','alt-right','survey'):
    for seg in read(n).split('BEGIN ')[1:]:
        a=seg.splitlines()[0]
        vals=balls(seg.split('RESULT ')[1].splitlines()[0])
        op,rawball,ol,oh,rl,rh=vals
        opt,R=pair(ol,oh),pair(rl,rh)
        soft=balls(seg.split('SHIFT ')[1])[0]
        assert Q(a) not in d and R.meet(opt-soft)
        d[Q(a)]=opt,soft,R
assert len(d)==23
for spin in '0.800 0.900 0.940 0.949 0.950 0.960 0.990'.split():
    opt,soft,R=d[Q(spin)]
    strings=[ibox(opt,9),ibox(soft,18 if spin=='0.800' else 16),ibox(R,9)]
    row=getrow(spin+' [')
    assert row==spin+' '+' '.join(strings),row
    register(row,'polar-interval')
    if spin=='0.800':
        for s in strings:assert raw.replace('\n','').count(s)>=2
        for s in strings[::2]:assert raw.count(s)==3
        assert opt.below('.5114','.5122') and R.below('-1.282','-1.280')
        assert R.hi<Q('-1.20') and opt.lo>Q('0.50') and soft.lo-3*opt.hi>Q('.256')
        exact=ibox(opt,17)
        assert exact in raw.replace('\n','')
        register(exact,'directed-endpoint')
        for v,a,b in [(opt,'-9.655','-9.639'),(R,'24.12','24.17')]:
            for pi in ('3.14159265358979','3.14159265358980'):
                assert (v*(-6*Q(pi))).below(a,b)
        assert Q('6.75')/(Q('1.2')*Q('3.14159265358980'))>Q('1.79')
        assert Q('.5122')-Q('1.79')==Q('-1.2778')
assert d[Q('.99')][1].hi<Q('.149162')
for spin in '0.94921177946 0.94921177955 0.9492117795055 0.9492117795065'.split():
    a=Q(spin)
    ties=a in (xa,xb)
    power=12 if ties else 10
    row=getrow(spin+' 10'+str(power)+' [')
    old,new=results(row)
    assert ibox(d[a][2]*10**power,6) in row
    encloses(new,d[a][2]*10**power)
    for h in (['linux-A','linux-B'] if ties else ['linux-A','linux-B','darwin']):
        for b in (256,512):
            seg=read(('ties-' if ties else 'fine-')+h).split('BEGIN '+str(b)+' '+spin+'\n')[1]
            z=balls(seg.split('FINAL ')[1].splitlines()[0])
            encloses(old,pair(z[-2],z[-1])*10**power)
    assert (old.hi<0 and new.hi<0) if a in (left,xa) else (old.lo>0 and new.lo>0)
    register(row,'crossing-sign')
assert right-left==Q('9e-11') and left<xa<xb<right
for n,s in ((10,'0.9492117795'),(12,'0.949211779506')):
    u=Q(1,2*10**n)
    assert Q(s)-u<=xa<xb<=Q(s)+u
    need(s);codes[s]='strict-rounding'
assert raw.count('0.949211779506,')>=1
need('0.9492117795055 <');need('< 0.9492117795065')
need('[0.94921177946,0.94921177955]')
secant=(d[right][2]-d[left][2])*Q(1,right-left)
need(ibox(secant,9));register(ibox(secant,9),'secant')
assert error<Q('.00120689034379')
need('0.00120689034379')
codes['0.00120689034379']='Cauchy-remainder'
# Recompute the derivative on ten pieces, independently of the printed table.
from certify import mat,wide,zero
def full(values,slope):
    inputs=[values[a]+wide('1e-14') for a in spins]
    v=[sum((x*c for x,c in zip(inputs,row)),zero) for row in mat]
    poly=I(min(t.lo for t in v),max(t.hi for t in v))
    optical=poly+wide(error+Q('1e-6'))
    return poly,optical,optical-slope
s=balls(one('softcheck','TAIL '))
slope=pair(s[-2],s[-1])
need(ibox(slope,10));register(ibox(slope,10),'soft-derivative')
p,o,r=full({x:d[x][0] for x in spins},slope)
need(ibox(p,9));register(ibox(p,9),'Bernstein')
line=getrow('Ten pieces, independent integrals')
assert line.endswith(ibox(o,9)+' '+ibox(r,9)),line
assert r.below('7.06','7.47')
assert raw.count('7.247313623')==raw.count('7.284426233')==2
for platform in ('linux-A','linux-B'):
    for b in (256,512):
        sub={}
        for prefix in ('fine','nodes-left','nodes-right'):
            for t in read(prefix+'-'+platform).split('BEGIN ')[1:]:
                bits,arg=t.splitlines()[0].split()
                if int(bits)!=b:continue
                v=balls(t.split('FINAL ')[1].splitlines()[0])
                sub[Q(arg)]=pair(v[-2],v[-1])+balls(t.splitlines()[1])[0]
        _,o,r=full(sub,I(Q('-6.164'),Q('-6.163')))
        assert getrow('Ten pieces, primary integrals').endswith(ibox(o,9)+' '+ibox(r,9))
for h in ('linux-A','linux-B','darwin'):
    for b in (256,512):
        a,b1,c,d1=balls(one('monoreplay-'+h,'PASS_MONO '+str(b)+' '))
        line=getrow('Six pieces, rounded ball inputs')
        for x,t in zip(results(line),[pair(a,b1),pair(c,d1)]):encloses(x,t)
        soft=balls(one('slope-'+h,'SOFT_D '+str(b)+' '))[0]
        need(ibox(soft,9));register(ibox(soft,9),'primary-derivative')
rec=read('validation')
for label in ['Ten pieces, primary','Ten pieces, independent','Six pieces, rational','Six pieces, rounded']:
    line=getrow(label)
    register(line,'Bernstein')
    if label.endswith('rational'):
        for printed in interval.finditer(line):assert printed[0] in rec.replace(' ','')
for part in ['0.5114520399,0.5121479601','-1.2813035385,-1.2806076184','0.92590500']:
    need(part);assert part in rec.replace(' ','');register(part,'primary-integral')
for n in ('0.9258883','0.9246811','1.2794063'):
    need(n)
assert balls(one('monoreplay-linux-A','BERN 256 -45 '))[0].below('.92588825','.92588835')
codes['0.9258883']='rounded-node-control'
for h in ("linux-A","linux-B","darwin"):
    for b in (256,512):
        assert balls(one("spins-"+h,"NEGATIVE_M "+str(b)+" 800 "))[0]==wide("3.67e-5")
codes["3.67"]="negative-azimuth"
# Tail budgets and scale handling
costs=[balls(one('tails','BUDGET '+s)) for s in ['False','True']]
sur=[balls(x) for x in records('survey-tail','BUDGET ')]
costs.append([max((k[j] for k in sur),key=lambda q:q.hi) for j in range(3)])
for i,lab in enumerate(['Low ','High ','Charged ']):
    line=getrow(lab)
    z=[Q(c)*Q(10)**int(e) for c,e in re.findall(r'([\d.]+)\s*×10(-?\d+)',line)]
    assert len(z)==3 and all(c[i].hi<t for c,t in zip(costs,z))
    register(line,'infinite-tail')
for row in records('tails','24 '):
    x,y=balls(row)
    bound='2.402e-14' if row.startswith('24 2 ') else '5.523e-18'
    assert x.hi<Q(bound) and y.hi<Q('5.288e-32')
for u in ('2.402','5.523','5.288','2.907','9.751'):need(u);codes[u]='tail-bound'
for row in records('tails','SOFT raw density omitted '):assert balls(row)[0].hi<Q('2.907e-17')
for token in '0.719 1.574 15.748 0.5129 340.968 371.538 0.8147 1.375 18.095 5.57 0.655 0.102 1.946 2.377'.split():
    need(token);codes[token]='scalar-bound'
for n,row in enumerate(('0 to 1/4 128 128 0','1/4 to 1.6 540 363 180','1.6 to 12 468 335 133','12 to infinity 144 118 26')):
    need(row)
    counts=one('guards','RANGE '+str(n)+' ').split()
    assert [counts[3],counts[5]]==row.split()[-2:]
for n in [65,18,6,48,64,29,30,20,31]:need(str(n)+'/'+str(n))
assert len(records('validation','REJECT '))==31
assert len(records('symbolic','PASS '))==29 and len(records('numerical','REJECT '))==20
assert len(records('lean','REJECT '))+len(records('lean-extra','REJECT '))==30
assert len(records('lean',"'KerrScreen."))==64
assert [sum(line.startswith(p+'-') for line in Path('provenance.tsv').read_text().splitlines()) for p in ['package','input','revised']]==[65,18,65]
# Check the numerical fields of the 22 references separately, in citation order.
meta=[
 '124 171302 2020 1906.11303','37 115009 2020 1912.06047',
 '106 125011 2022 2203.07780','129 261102 2022 2203.08502',
 '2 111 124054 2025 2409.17464','2 2026 2606.27859',
 '110 045019 2024 2405.13221','132 121501 2024 2402.14171',
 '108 125017 2023 2307.07467','2024 2405.18604','2025 2509.00978',
 '67 022303 2026 2510.17623','2026 2602.09796','2 2024 2409.02670',
 '2025 2503.24114','2026 2604.06283','2026 2604.04877',
 '321 629 2013 1201.0463','110 024070 2024 2402.00818',
 '185 635 1973','58 072501 2017 1607.02759','66 1281 2017 1611.02831']
refstart=raw.index('[1] N. Zilberman')
refs=re.split(r'(?m)^\[(\d+)\] ',re.sub(r"\f[0-9]+\n","\n",raw[refstart:]))
assert len(refs)==45
for idx,expect in enumerate(meta,1):
    assert int(refs[2*idx-1])==idx
    got=rx.findall(refs[2*idx])
    assert got==expect.split(),(idx,expect,got)
# Every raw numeric span is retained, including collapsed superscripts. Page,
# reference and formula symbols carry no claim of numerical certification.
ann={}
for name in ['OPPOSITE_SIGN_THEOREM','CRITICAL_SPIN_CERT','MONOTONICITY','SOFT_DERIVATIVE','OPTICAL_REGULARITY','PROOF','GAUGE_CANCELLATION','PRIORITY','BREAKER']:
    for word in rx.findall(Path(name+'.md').read_text()):ann.setdefault(word,name)
for name in ['independent.cpp','survey.py','tails.py','guards.cpp','softcheck.cpp','certify.py','src/monotone.py','src/guard.cpp','src/verify.py','mathcheck.py','qualitative.py','lean/Screen.lean']:
    for word in rx.findall(Path(name).read_text()):ann.setdefault(word,name)
for n in '0.5114 0.5122 1.282 1.280 1.20 0.50 0.256 9.655 9.639 24.12 24.17 1.79 1.2778 1.2 6.75 7.06 7.47 6.164 6.163'.split():codes[n]='consequence'
for n in '0.948 0.149162 0.862 0.870 1.1'.split():codes[n]='antecedent'
for n in ['0.949211779505','0.9492117795','0.949211779506']:
    assert n in ann
    codes.setdefault(n,'spin-argument')
for n in ['0.29','0.7','0.8','0.9','0.6','1.6']:codes[n]='solver-parameter'
for n in ['0.3142','453','161.8','301.04','1016','2228','1040','32030','10160','10375','1010','1012','1021','131012','104','106','107']:
    codes[n]='joined-math'
for n in '4.37 86 256 512 320 148'.split():codes[n]='version-or-precision'
for n in '65 48 64 29 30 20 31 68'.split():codes[n]='verified-count'
for n in '348 339 259 331 540 363 180 468 335 133 144 118 26 3200 120 112 78 130 128 270 432'.split():codes[n]='grid'
for n in '99 102 105 111 114'.split():codes[n]='cited-equation'
for n in ['7.265','3.5','4.0','4.5','5.0','0.0','0.4']:codes[n]='plot'
figranges=[(raw.index(beg),raw.index(end)) for beg,end in [
    ('-1.2 -0.8 -0.4','FIG. 1.'),('2 4 6 8 10 12 14 16 18 20','FIG. 2.'),('-84 -72 -60','FIG. 3.')]]
pages=raw.split('\f')
if not pages[-1].strip():pages.pop()
assert len(pages)==34
offset=0
ledger=['page\tordinal\ttoken\tsource-or-role']
bad=[]
stats=Counter()
for page_no,page in enumerate(pages,1):
    if page_no>1:assert page.lstrip().startswith(str(page_no)+'\n')
    for idx,match in enumerate(rx.finditer(page),1):
        token=match[0]
        pos=offset+match.start()
        context=page[page.rfind('\n',0,match.start())+1:page.find('\n',match.start())]
        key=codes.get(token)
        if page_no>1 and idx==1:key='page'
        elif pos>=refstart:key='bibliography'
        elif any(a<=pos<b for a,b in figranges):key='figure'
        elif page_no==1 and ('Dated' in context or 'December' in context):key='date'
        elif re.search(r'\([IVX]+\.$',page[:match.start()]):key='equation'
        elif '4.37.1' in context and token in ('4.37','1'):key='Lean-version'
        elif re.search(r'\d+/\d+',context) and ' /' not in context and token in ('65','18','6','48','64','29','30','20','31') and page_no>=30:key='record-count'
        elif token in ('99','102','105','111','114') and page_no<15:key='cited-equation'
        elif token=='1.1' and 'Theorem' not in context:key='OPTICAL_REGULARITY'
        elif token=='108' and 'rectangles' not in context:key='joined-math'
        elif token=='1010' and '0.949' in context:key='joined-power-10'
        elif token=='1012' and '0.949' in context:key='joined-power-12'
        elif token.isdigit() and int(token)<=60:
            key='formula-or-index' if token in ann else None
        elif token in ('37','86','4.37'):key='platform'
        elif token in ('114','144') and page_no<24:key='formula'
        elif token=='320' and 'steps' in context:key='grid'
        elif token in ('0.900','0.940','0.949','0.950','0.960','0.990') and not context.startswith(token+' ['):key='survey-argument'
        if key is None:key=ann.get(token)
        if key is None:bad.append((page_no,token,context))
        stats[key]+=1
        ledger.append(f'{page_no}\t{idx}\t{token}\t{key}')
    offset+=len(page)+1
assert not bad,bad
assert sum(stats.values())==len(rx.findall(raw))==len(ledger)-1
payload='\n'.join(ledger)+'\n'
if '--emit' in sys.argv:Path('numeric-tokens.tsv').write_text(payload)
else:assert payload==Path('numeric-tokens.tsv').read_text()
print('PASS',len(ledger)-1,'of',len(rx.findall(raw)),'raw numeric tokens across',len(pages),'pages')
print('PASS 7 spin rows, 4 sign tests, tail budgets, derivative enclosures, rounding, 22 bibliographic records')
print(dict(stats))
