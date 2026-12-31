"""Verify the extracted numeric tokens of the typeset paper and write a page ledger.
Run in the data root with the directory containing manuscript.tex, references.bib,
raw.txt and the three extracted figure text files as the only argument.
"""
from pathlib import Path
from decimal import Decimal as D,getcontext,ROUND_CEILING
from fractions import Fraction as F
import re,sys,math,collections
getcontext().prec=140
def need(test,detail):
    if not test:raise ValueError(detail)
def read(name):return Path(name).read_text()
a=Path(sys.argv[1])
src=read(a/'manuscript.tex')
bib=read(a/'references.bib')
raw=read(a/'raw.txt').replace('−','-')
p=Path('phase/evidence')
c=Path('cone/evidence')
i=Path('independent/data')
pages=raw.rstrip('\n\f').split('\f')
need(len(pages)==36,'page count')
for n,page in enumerate(pages[1:],2):
    need(page.strip().split()[0]==str(n),n)
token=r'\d+(?:\.\d+)?'
def tokens(text):return re.findall(token,text)
def citevals(data):
    return set(re.findall(r'arXiv:(\d{4}\.\d{4,5})',data))
need(citevals(raw)==citevals(bib) and len(citevals(raw))==36,'preprint identifiers')
refs=re.findall(r'^\[(\d+)\] ',raw[raw.index('[1] E. Poisson'):],re.M)
need(list(map(int,refs))==list(range(1,46)),'reference numbers')
ledger={}
def record(key,label):
    ledger.setdefault(str(key),label)
def exact(key,label):
    z=D(key)
    if '.' in str(z):record(z,label)
    coordinates.setdefault(z,label)
def quant(value,places):
    return D(value).quantize(D(1).scaleb(-places))
def rounded(value,places,label):
    z=quant(value,places)
    record(abs(z),label)
    return z
def present(s):
    need(s in raw,s)
def signed(z):return format(z,'+f')
coordinates={}
def rows(name):return read(name).splitlines()
def values(s):return re.findall(r'[-+]?\d*\.\d+(?:[Ee][-+]?\d+)?',s)
def rowcheck(name,data):
    lines=[' '.join(line.split()) for line in raw.splitlines()]
    for row in data:
        need(' '.join(row.split()) in lines,(name,row))
    print(name,len(data),'rows')
# Literal signed rational coefficients, including zeros omitted by the cubics.
R=rows(i/'roots-arm.txt')
coeff={r.split()[0]:list(map(F,r.split()[1:])) for r in R[1:6]}
col=[coeff[k] for k in ('avg','F2','neutrino')]
rowcheck('rational polynomials',[' '.join([str(j)]+[str(v[j] if j<len(v) else 0) for v in col]) for j in range(6)])
ints={r.split()[0]:list(map(int,r.split()[2:])) for r in rows(i/'coeffs')}
for key in ints:
    den=80640 if key=='neutrino' else 249480
    need([v*den for v in coeff[key]]==ints[key],key)
rowcheck('integer columns',[' '.join(map(str,z)) for z in zip(*(ints[k] for k in ['pole','avg','equator']))])
for key in ('pole','avg','equator'):
    q=sum(coeff[key])
    need(str(q).replace('/','\n').lstrip('-') in raw,key)
need(sum(coeff['equator'])==F(-23,62370) and sum(ints['equator'])==-92,'gap')
area=-sum(coeff['equator'])/(sum(coeff['pole'])-sum(coeff['equator']))
need(area==F(46,25839),'belt')
rounded(str(math.degrees(math.asin(math.sqrt(area)))),4,'belt half-width')
need(coeff['avg'][1]-4*coeff['avg'][0]==F(-6551,249480),'fixed charge')
for key in [*ints,'flip']:
    lam=D(next(v for v in R if v.startswith(key+' alpha ')).split('lambda [')[1].split()[0])
    rounded(lam,8 if key=='flip' else 6,'root projection '+key)
    if key=='flip':continue
    for N in [55,66,100]:
        b=10**N
        lo=int(lam*b) if N<=66 else int(next(v for v in R if v.startswith('strict '+key+' 100 ')).split()[3])
        def sign(u):
            return sum(z*u**(2*j)*(b*b-u*u)**(len(ints[key])-1-j) for j,z in enumerate(ints[key]))
        need(sign(lo)<0<sign(lo+1),(key,N))
        if N==55:
            t='0.'+str(lo)
            present(t)
            record(t,'strict integer and kernel interval '+key)
            need(str(lo)+'/10^55' in read('cone/lean/Bounds.lean'),key)
# IWP mixed-ratio checks.
l=rows(c/'arm.log')
ratios=[D(v.split('ratio [')[1].split()[0]) for v in l if v.startswith('B_e')]
bounds=[D(v.split('[')[1].split()[0]) for v in l if v.startswith('absolute bound')]
for n,v in enumerate([v for v in l if v.startswith('jets ')][:3]):
    s,theta=v.split()[1:3]
    for z in (s,theta):exact(z,'stationary point')
    q=rounded(ratios[n],9,'curvature ratio')
    b=bounds[n]*D('1e73')
    h=b.quantize(D('1') if n==2 else D('0.01'),rounding=ROUND_CEILING)
    record(h,'outward interval')
    present(f'{s} {theta} {q} {h}')
for z in ('0.047','0.013'):
    need(z in read('cone/src/iwp.py'),z)
    exact(z,'finite field')
for bound,z,pow10 in [(max(bounds[:3]),'1.74',-71),(max(bounds[3:]),'1.51',-148)]:
    need(bound<D(z)*10**D(pow10),z)
    record(z,'strict stationary bound')
# Index finite arithmetic by system, configuration and precision.
balls={}
for kind in ['grid-arm','repeat-arm','revival-arm','extra']:
    for line in rows(p/(kind+'.txt')):
        w=line.split()
        C=line.split(' C=')[1].split()[0]
        if C=='nan':
            need(w[0]=='256' and (w[2],w[3]) in [('.98','.1989'),('.965','.262')],line)
            continue
        if w[0]!='512':continue
        for z in w[2:4]:exact(z,'grid coordinate')
        balls[w[1],D(w[2]),D(w[3]),int(w[4])]=D(C[1:])
def ball(k,q,x,L):return balls[k,D(q),D(x),L]
ctrl={}
for line in rows(i/'controls.txt'):
    s,q,x,_,L,_,_,_,N,_,C=line.split()
    ctrl[s,D(q),D(x),int(L)]=D(C)
def control(k,q,x,L):return ctrl[k,D(q),D(x),L]
table=[]
for q,x1,x2,L in [('0','0.861966','0.861974',8),('0.2','0.8440','0.8445',7),('0.4','0.7881','0.7886',7),('0.6','0.6830','0.68346',7),('0.8','0.4931','0.4935',7),('0.9','0.3204','0.3208',7),('0.95','0.1566','0.1570',7),('0.96','0.0908','0.0911',7),('RN','0.965019','0.965022',7)]:
    pair=[(q,x) if q!='RN' else (x,'0') for x in (x1,x2)]
    C=[ball('pole',u,v,L) for u,v in pair]
    need(C[0]>0>C[1],'polar orientation')
    for (u,v),z in zip(pair,C):need(z*control('pole',u,v,8 if q=='RN' else L)>0,'independent pole')
    table.append(('a = 0 Q' if q=='RN' else f'Q = {q} a')+f' {x1} {x2} '+' '.join(signed(rounded(z*10**9,3 if q in ('0','RN') else 2,'polar pair')) for z in C))
    if q in ('0','RN'):rounded((D(x1)+D(x2))/2,5,'axis midpoint')
rowcheck('polar',table)
table=[]
for q,x1,x2 in [('0.965','0.25915','0.25930'),('0.980','0.1975','0.1980'),('0.992','0.1255','0.1260')]:
    v=[func('eq',q,x,L) for func,L in [(ball,5),(control,6)] for x in [x1,x2]]
    need(v[0]<0<v[1] and v[2]<0<v[3],q)
    table.append(f'{q} {x1} {x2} '+' '.join(signed(rounded(z*10**8,4,'equatorial pair')) for z in v))
rowcheck('revivals',table)
for q,x,L in [('.98','.1989',4),('.965','.262',6)]:
    v=ball('eq',q,x,L)
    need(v>0,q)
    z=rounded(v*10**6,5,'512-bit partner')
    need(re.search(r'\+'+re.escape(str(z))+r'\s*×\s*10-6',raw),q)
rounded(control('pole','.98','.198',7)*10**7,5,'independent polar control')
table=[]
for func,rule,L,N in [(ball,'Gauss',6,8),(ball,'Gauss',8,11),(control,'Fejér',7,16),(control,'Fejér',8,20)]:
    v=[func(k,'.9','0',L)*10**5 for k in ('df','rn')]
    need(v[0]>0>v[1],'DF')
    table.append(f'{rule} ({L},{N}) '+' '.join(signed(rounded(z,8,'DF versus axial')) for z in v))
    for z in v:rounded(z,5,'DF versus axial')
rowcheck('spherical comparison',table)
for file in ['extend','edge']:
    for line in rows(p/(file+'.txt')):
        if 'a=0.8332 Q=0.4' in line:
            rounded(D(line.split('eq=')[1].split()[0])*10**6,2,'cutoff sensitivity')
        if 'a=0.8332' in line or 'a=0.8325' in line:exact(line.split('a=')[1].split()[0],'cutoff coordinate')
# Slow spin: recompute the extrapolants and displacements from raw differences.
jets={D(r.split()[0][2:]):D(r.split('C2=')[1].split()[0]) for r in rows(i/'jet.txt')}
slopes={D(r.split()[1]):D(r.split()[3]) for r in rows(i/'adaptive.txt') if r.startswith('charge ')}
table=[]
for j,r in enumerate(v for v in rows(i/'shifts.txt') if v.startswith('Q ')):
    arow=r.split()
    q,h,dq,s,dh,half=[D(arow[arow.index(f)+1]) for f in ['Q','da','dq','slope','C2','half']]
    for z in [q,h,h/2,dq]:exact(z,'slow rotation inputs')
    ext=(4*half-dh)/3
    vals=[str(q)]
    for v,exp,places in zip([s,ext,jets[q]],[[0,0,0],[-4,-3,-3],[-6,-6,-6],[-7,-7,-7]][j],[9 if j==0 else 8,8,8]):
        vals.append(signed(rounded(v*D(10)**(-exp),places,'spin coefficient'))+(f' ×10{exp}' if exp else ''))
    if j<3:
        vals.append(signed(rounded(-ext/s,[2,3,4][j],'motion')))
        rounded(-jets[q]/slopes[q],5 if j==0 else 6,'axial slope and spin jet')
        rounded(slopes[q]*(10**6 if j==2 else 1),[9,12,8][j],'charge difference')
    else:
        vals.append('—')
        rounded(2*ext*10**7,3,'interior curvature')
    if not j:rounded(-ext/s,5,'low-charge displacement')
    table.append(' '.join(vals))
rowcheck('spin differences',table)
for line in rows(i/'refined.txt'):
    if line.startswith('Q '):exact(line.split()[3],'refined step')
for line in rows(p/'ports.txt'):
    if line.startswith('Q 0.59759669 da 0.0005'):rounded(line.split()[-1],5,'alternate precision')
for line in rows(p/'checks.txt'):
    if line.startswith('Q='):exact(line.split()[0][2:],'curvature scan')
table=[]
for line in [v for v in rows(p/'finite.txt') if v.startswith('a=')][:10]:
    a0,q=[D(t.split('=')[1]) for t in line.split()[:2]]
    for z in (a0,q):exact(z,'coupled coordinates')
    if len(table)>=4:continue
    alt=next(r for r in rows(p/'survey.txt') if r.startswith(f'{a0.normalize()} {q.normalize()} 4 7 7 11 2 11 all '))
    v=D(line.split('C=')[1].split()[0])*10**6
    w=D(alt.split('all ')[1].split()[0])*10**6
    table.append(f'{q:.3f} {a0:.3f} '+' '.join(str(rounded(z,5 if z>1 else 6,'positive coupled trace')) for z in (v,w)))
rowcheck('coupled samples',table)
for line in rows(p/'kerr-extrapolation.txt'):
    if line.startswith('separable'):rounded(values(line)[0],10,'Kerr axis')
    if line.startswith('C03'):
        rounded(values(line.split('C0 ')[1])[0],9,'Kerr intercept')
        rounded(values(line.split('percent error')[1])[0],5,'relative discrepancy')
for line in rows(p/'columns.txt')[:3]:
    rounded(values(line.split('mix')[1])[0],8,'incident column')
    exact(line.split('sigma ')[1].split()[0],'incident frequency')
for line in rows(c/'finite.log'):
    if line.startswith('0.8 1e-5 1 1.6 '):
        exact(line.split()[3],'incident frequency')
        for v in values(line.split('640 ')[1])[:2]:exact(v,'phase test')
rounded(max(abs(D(line.split()[7])-1) for line in rows(c/'finite.log') if line.split()[1]=='1e-5' and line.split()[7]!='axis-zero')*10**4,2,'largest mode residual')
for line in rows(i/'verification.txt'):
    if line.startswith('projected comparisons'):rounded(D(line.split()[-1])*10**13,1,'projected discrepancy')
    if line.startswith('Q '):
        exact(line.split()[1],'neutral sum')
        rounded(line.split()[3],5,'constituent')
need('-2.543197' in read(c/'nu-refine.log'),'unstable tail')
record('2.543197','unstable tail')
v=min(abs(D(t.split()[-1])) for t in rows(i/'integration.txt') if len(t.split())==3 and t.split()[0] in ints)
rounded(v*10**68,2,'direct integration')
for z in ['0.19','5.4','4.7']:
    need(z+'L' in read('independent/finite_control.cpp'),z)
    record(z,'comparison method')
for z in ('0.03','0.05','0.99'):
    need(z in read(p/'extendedK.txt'),z)
    exact(z,'Kerr extrapolation input')
for z in ('0.9650','0.862','0.870','3.6','3.8','0.1'):
    need(z in src,z)
    record(z,'literature or comparison criterion')
need('4.37.1' in read(p/'base.log'),'kernel version')
record('4.37','kernel version')
for z in citevals(bib):record(z,'bibliography')
ticks=set()
chartspots=set()
whole=list(re.finditer(token,raw))
combined=[m.group() for m in whole]
for k in ('phase','latitude','steps'):
    data=tokens(read(a/(k+'.txt')))
    need(' '.join(data) in ' '.join(tokens(raw)),k+' figure')
    ticks.update(data)
    locs=[j for j in range(len(whole)) if combined[j:j+len(data)]==data]
    need(len(locs)==1,k)
    chartspots.update(range(locs[0],locs[0]+len(data)))
# Integer accounting also covers indices, powers, section locators, and joined
# superscripts. An exponent joined to a base in raw text is a single token.
source=set(tokens(src))
refnumbers=set(tokens(bib))
cert=set(tokens('\n'.join(read(x) for x in [i/'coeffs',i/'roots-arm.txt',p/'cone-arm.txt',i/'verification.txt',c/'arm.log'])))
exceptions={'1055':'10^55','101':'harmonic index','111':'harmonic index','201':'harmonic index','01':'Ricci index','106':'10^6','108':'10^8','109':'10^9'}
counts=collections.Counter()
out=['page\tordinal\ttoken\tcomparison']
miss=set()
for n,page in enumerate(pages,1):
    for k,m in enumerate(re.finditer(token,page),1):
        key=m.group()
        label=ledger.get(key)
        if len(out)-1 in chartspots:label='plot label verified against vector source'
        if not label and '.' in key:label=coordinates.get(D(key))
        if '.' not in key and re.search(r'\[[\d, –-]*$',page[:m.start()]) and re.match(r'[\d, –-]*\]',page[m.end():]):
            need(1<=int(key)<=45,key)
            label='numbered reference'
        if '.' not in key and re.search(r'\([IVX]+\.$',page[:m.start()]):label='equation locator'
        if not label and '.' not in key:
            if k==1 and n>1:label='pagination'
            elif key in exceptions and key not in source:label=exceptions[key]
            elif n>=35 and key in refnumbers:label='bibliographic number'
            elif key in cert and key in source and int(key)>45:label='source and certification data'
            elif key in source:label='formula, index or protocol in source'
            elif key in ticks:label='plot tick'
        if not label:miss.add((n,key))
        counts[label]+=1
        out.append(f'{n}\t{k}\t{key}\t{label}')
need(not miss,sorted(miss))
need(sum(ints['pole'])==51586 and sum(ints['avg'])==17134,'unity check')
need('23\n62370' in raw and '46/25839' in raw,'equatorial and latitude fractions')
for d,ref in [('10-55','Bounds.lean'),('10-54','cone-arm.txt'),('10-48','Cone.lean')]:
    need(d in raw,d)
    f={'Bounds.lean':'cone/lean/Bounds.lean','cone-arm.txt':p/'cone-arm.txt','Cone.lean':'phase/formal/Cone.lean'}[ref]
    need(re.search(r'10\s*\^\s*'+d[3:],read(f)),d)
for label,vals in [('Cone',71),('Scalar',5),('A',24),('B',24),('Matching',42),('Roots',38),('Bounds',7)]:
    need(re.search('^'+label+' .* '+str(vals)+'$',raw,re.M),(label,vals))
    need(label+' '+str(vals) in read(i/'verification.txt'),label)
for label,v in [(r'211 named',211),(r'82 live',82),(r'76 and',76),(r'135\.',135)]:
    need(re.search(label,raw),v)
need('negative' in raw and len(re.findall(r'C=nan',read(p/'grid-arm.txt')+read(p/'extra.txt')))==2,'unresolved')
need(len(out)-1==len(tokens(raw)),'coverage')
Path('numbers.tsv').write_text('\n'.join(out)+'\n')
print('All',len(out)-1,'numeric tokens accounted for across',len(pages),'pages.')
for label,n in sorted(counts.items()):print(label,n)
