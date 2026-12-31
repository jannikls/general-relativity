"""Reconcile numeric tokens in the preprint and compare reported data to the records.
Run from the collection root. Argument is a built source directory containing
manuscript.tex, manuscript.aux, manuscript.bbl, raw (pdftotext -raw), and
one .txt per figure (pdftotext -raw on each figure PDF).
"""
from pathlib import Path
from collections import Counter
import sys,re,json,math
from decimal import Decimal as D, getcontext, ROUND_CEILING
from fractions import Fraction
getcontext().prec=100
def check(ok,*label):
    if not ok: raise ValueError(label)
def tok(t): return Counter(re.findall(r"\d+(?:\.\d+)?",t))
base=Path(sys.argv[1])
raw=(base/'raw').read_text()
aux=(base/'manuscript.aux').read_text()
src=(base/'manuscript.tex').read_text().split(r'\begin{document}')[1].split(r'\renewcommand{\bibfont}')[0]
bbl=(base/'manuscript.bbl').read_text()
refs=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
cites=dict(re.findall(r'\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
def cite(m):
    ids=[cites[v] for v in m[1].split(',')]
    if len(ids)>2 and int(ids[-1])-int(ids[0])==len(ids)-1: ids=[ids[0],ids[-1]]
    return ','.join(ids)
s=re.sub(r'\\(?:ref|sct|eqref)\{([^}]+)\}',lambda m:refs[m[1]],src)
s=re.sub(r'\\cite\{([^}]+)\}',cite,s)
s=re.sub(r'\\label\{[^}]+\}|\\hspace\{\d+mm\}|\\multicolumn\{\d+\}|\[-2pt\]|\\cmidrule\(lr\)\{\d-\d\}|\{4pt\}', '', s)
s=s.replace(r'\HH','H_0').replace(r'\three','3/2').replace('25.&0','25.0')
s=re.sub(r'\\t?frac(\d)(\d)',r'\1/\2',s)
expected=tok(s)
expected.update(tok(re.sub(r'\\href\{[^}]+\}|\\begin\{thebibliography\}\{99\}','',bbl)))
expected.update(cites.values())
check(len(cites)==29,'references')
eqtags=[]
romans='I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI XVII XVIII XIX'.split()
th=0
for rn,sec in zip(romans,src.split(r'\section{')[1:],strict=True):
    n=len(re.findall(r'\\begin\{(?:equation|align)\}',sec))
    for block in re.findall(r'\\begin\{align\}(.*?)\\end\{align\}',sec,re.S):
        block=re.sub(r"\\begin\{pmatrix\}.*?\\end\{pmatrix\}","",block,flags=re.S)
        n+=block.count('\\\\')-block.count(r'\nonumber')
    eqtags.extend('('+rn+'.'+str(i)+')' for i in range(1,n+1))
    expected.update(str(i) for i in range(1,n+1))
    statements=re.findall(r'\\begin\{(lemma|definition|proposition|corollary)\}',sec)
    expected.update(str(i+1) for i in range(len(statements)))
    th+=sec.count(r'\begin{theorem}')
expected.update(str(i+1) for i in range(th))
actualTags=Counter(re.findall(r'\([IVX]+\.\d+\)',raw))
refTags=Counter('('+refs[a]+')' for a in re.findall(r'\\eqref\{([^}]+)\}',src))
check(actualTags==Counter(eqtags)+refTags,actualTags-(Counter(eqtags)+refTags),(Counter(eqtags)+refTags)-actualTags)
pages=raw.rstrip().split('\f')
for i,page in enumerate(pages[1:],2):
    check(page.startswith(str(i)+'\n'),'pagination',i)
    expected.update([str(i)])
for i,name in enumerate(('poles','thermal','rays'),1):
    expected.update([str(i)])
    expected.update(tok((base/(name+'.txt')).read_text()))
actual=tok(raw)
print('pages',len(pages),'equation labels',len(eqtags),'raw numeric tokens',sum(actual.values()),'unique',len(actual))
print('extraction only',actual-expected,'source only',expected-actual)
check(actual==expected,'source ledger')
print('Source multiset including numbering, bibliography and figures matches every token.')


cert=Path('certificates')
def log(name): return (cert/(name+'.log')).read_text()
def records(name):
    result={}
    for s in (cert/(name+'.jsonl')).read_text().splitlines():
        v=json.loads(s)
        key=(v.get('prec',v.get('bits')),v['i'])
        check(key not in result,key)
        result[key]=v
    return result
def shown(a,n,mode=None):
    v=D(a)
    return str(v.quantize(D('1e'+str(v.adjusted()-n+1)),rounding=mode))
def sci(a,n,mode=None):
    v=D(a)
    return (shown(v.scaleb(-v.adjusted()),n,mode),str(-v.adjusted()))
def ball(s):
    v,r=s.strip('[]').split(' +/- ')
    return D(v),D(r)
compact=re.sub(r"(?<=[a-z])-\n(?=[a-z])","",raw).replace("−","-")
compact=re.sub(r"\s+","",compact)
def need(s):
    check(re.sub(r'\s+','',s) in compact,'missing',s)
measured=Counter()
expectedSci=Counter()
grid=json.loads(Path('code/grid.json').read_text())
check(len(grid)==132 and [g[0] for g in grid]==list(range(132)), 'grid')
check(len(set((a,q) for i,t,a,q,w,l,m in grid[:128]))==16,'backgrounds')
check(set(g[4] for g in grid[:128])=={'1/100','1/10','1/2','2'},'frequencies')
for i,t,a,q,w,l,m in grid[128:]:
    need(f'{i} {float(Fraction(a))} {float(Fraction(q))} {float(Fraction(w))} {l} {m} '+('+' if i==130 else '-'))
need('(0.9,0.1),(0,0.1),(0.99,0.01)')
for idx in range(3):
    prefix='run'+'ABC'[idx]+'-'
    ep,mid,early=[records(prefix+k) for k in ('balls','improved','scatter')]
    for rows,n in [(ep,135),(mid,132),(early,132)]:
        check(set(rows)=={(b,i) for i in range(n) for b in (256,512)},prefix,n)
    for (b,i),z in ep.items():
        measured['endpoint']+=1
        for key in ['endH','endI','transfer']+(['skew','orbit'] if i not in range(128,132) else []):
            value,radius=ball(z[key]) if z[key]!='0' and not z[key].startswith('[+/-') else (D(0),D(0) if z[key]=='0' else D(z[key][4:-1]))
            check(abs(value)<=radius and abs(value)+radius<D(2)**(40-b),key,b,i)
    for b in (256,512):
        group=[mid[b,i] for i in range(132)]
        main=group[:128]
        measured['axisymmetric']+=len(main)
        measured['signed']+=len(group)-len(main)
        peak,row=max((abs(D(z['thermal'])),z['i']) for z in main)
        check(row=={256:125,512:124}[b],row)
        if idx==0: expectedSci[sci(peak,10,ROUND_CEILING if b==512 else None)]+=1
        gap,i=min((D(z['wr'])-1,z['i']) for z in main)
        check(i==124 and gap>0,'minimum',i)
        if idx==0 and b==256: expectedSci[sci(gap,9)]+=1
        for name,val in [('Tph','Tphysical'),('Tx','Ttransformed')]:
            need(val+'≃'+shown(group[82][name],19))
        v,r=ball(ep[b,82]['ratio'])
        need('R≃'+shown(v,19))
        check(r<D('4e-56'),'radius')
        check(grid[82][2:5]==['4/5','3/10','1/2'],'example')
        for tag,n in [('K',24),('R',24),('B',32),('E',48),('m',4)]:
            selected=[z for z in group if z['tag']==tag]
            check(len(selected)==n,tag)
            for k in ['thermal']+(['flux'] if tag!='m' else []):
                a=max(abs(D(z[k])) for z in selected)
                pair=sci(a,3,ROUND_CEILING)
                if idx==0: expectedSci[pair]+=1
        bad=[i for i in range(128) if max(abs(D(early[b,i][k])) for k in ('flux','thermal'))>=D('1e-27')]
        if b==256:
            need(','.join(map(str,bad)))
            a,i=max((abs(D(early[b,i]['thermal'])),i) for i in range(128))
            check(i==94,'early peak')
            if idx==0: expectedSci[sci(a,6)]+=1
        else: check(not bad,'first pass',bad)
    for title,tag,n in [('Near Kerr','K',24),('Static and slow rotation','R',24),('Interior','B',32),('Near-extremal arc','E',48),('Signed comparison','m',4)]:
        vals=[]
        for k in ['thermal']+(['flux'] if tag!='m' else []):
            for b in (256,512):
                peak=max(abs(D(z[k])) for (prec,i),z in mid.items() if z['tag']==tag and prec==b)
                a,e=sci(peak,3,ROUND_CEILING)
                vals.append(a+'×10-'+e)
        need(title+str(n)+''.join(vals))
check(measured==dict(endpoint=810,axisymmetric=768,signed=24),measured)
for s in ('810 evaluations','768 axisymmetric','24 prescribed signed','135 inputs','132 distinct','128 axisymmetric','row 125','row 124','94. At 512 bits'):
    need(s)
print('Rows checked',dict(measured),'including both precisions and three executions.')
print('All 18 family bounds, both global maxima, row identities, first pass, example and determinant margin checked.')
vals=log('minimum').splitlines()
seed=[row for row in vals if row.startswith('record')][-1].split()[1:]
for value in seed[:4]: need(value)
need(f"{int(vals[-1].split()[4]):,}")
expectedSci[sci(seed[-1],6)]+=1
dense=log('ritz').splitlines()
check('prec 2048' in dense[0] and len(dense)==4,'dense')
nr=ball(dense[0].split('N(seed) ')[1].split(' bracket')[0])[0]
check(nr<0,'seed')
expectedSci[sci(nr,16)]+=1
center=ball(dense[0].split('bracket ')[1])[0]
need(str(center))
for n,line in zip((50,70,100),dense[1:]):
    check(f'counts {n} {n-1} negative counts ({n-1}, {n})' in line,n)
    need(f'{n}+{n-1} {n+n-1} {n-1} {n}')
    v,r=ball(line.split('N(bracket) ')[1])
    check(v>r and r<D('8e-46'),line)
    check(str(v).split('E')[0] in log('refine'),'banded')
expectedSci[sci(v,23)]+=1
expectedSci[('8','46')]+=1
expectedSci[('4','56')]+=1
skew=log('skew').splitlines()
import ast
val=max(abs(D(i)) for row in skew for i in ast.literal_eval(row.split('trap: ')[1].split(' |')[0])[-1])
expectedSci[sci(val,6)]+=1
off=[abs(D(i)) for row in skew for i in ast.literal_eval(row.split('): ')[-1])]
check(len(skew)==4 and min(off)>D('0.438') and max(off)<D('0.744'),'skew')
need('1,000,000')
foundSci=Counter(re.findall(r'(-?\d+(?:\.\d+)?)\s*×\s*10-(\d+)',raw.replace('−','-')))
check(expectedSci==foundSci,expectedSci-foundSci,foundSci-expectedSci)
print('Checked all',sum(foundSci.values()),'scientific-notation products. Dense inertia, raw seed and skew comparisons passed.')
for name in 'Source Angular Regular Limits Spectrum HalfLine Boundary'.split():
    n=len(re.findall(r'^theorem ',Path('lean',name+'.lean').read_text(),re.M))
    need(name+str(n))
check('127/127 unique' in log('verification') and '4.37.1' in log('build'),'formal')
check(len(log('axioms').splitlines())==127,'axioms')
for label,n in [('Mutants',40),('RBad',13)]:
    check(label+' '+str(n)+' rejected' in log('verification'),label)
for mode in ('normal','-O'):
    check(log('faults').count(mode+' exit 1')==12 and log('faults').count(mode+' exit 0')==7,mode)
for item in ['4.37.1','Total 127','53 altered','40 supplied','13 independently','14 errors','2048 bits','1024-bit']: need(item)
check(len(log('low').splitlines())==20 and all(len(log(k).splitlines())==8 for k in ('high55','high77')),'ancillary')
print('Formal, regression and ancillary counts passed.')
identifiers='1607.02759 1910.02854 2102.06734 2105.13329 1405.3620 2002.07228 2105.14379 2311.07408 2407.10750 2007.07211 2302.08916 2608.26034 2609.06344 2612.36763 2609.33661 2610.07142 2610.10529 2612.14297 2612.18145 2612.23784 2612.34877 2612.45420 2612.02618'.split()
check(Counter(re.findall(r'arXiv:(\d{4}\.\d+)',raw))==Counter(identifiers),'preprint IDs')
for v in ('185, 635 (1973)','185, 649 (1973)','65, 3 (1973)','38, 1 (1974)','193, 443 (1974)','Oxford (1983)','30, 1301 (1989)'): need(v)
print('Verified all preprint identifiers and classical citation numbers.')
from math import expm1,sqrt
def pole(t,sign):
    L=1.1+0.7*t
    return .5+((L-1.5)*(L*L-1.5)+sign*.5*(L*L-2.5))/1.6
def heat(t,p):
    return p if not t else -expm1(-4*t)/(-expm1(-4*t/p) if p else 1)
def lower(t):
    r=3+4*t
    return 27/(r*r+sqrt(r*(r+6))*(r-3))/4
count=0
for name,fs in [('poles',[lambda t:pole(t,1),lambda t:pole(t,-1)]),
                ('thermal',[lambda t,p=p:heat(t,p) for p in (.8,.5,.2,0)]),
                ('rays',[lambda t:(3+4*t)/(1+4*t)/4,lower])]:
    plots=re.findall(r'plot coordinates \{([^}]*)\}',Path('figures',name+'.tex').read_text())
    for plot,fn in zip(plots,fs,strict=True):
        points=re.findall(r'\(([-.0-9]+),([-.0-9]+)\)',plot)
        check(len(points)==121,name)
        for i,(t,y) in enumerate(points):
            check(abs(float(t)-i/120)<=.0000051 and abs(float(y)-fn(i/120))<=.00000051,name,i)
            count+=1
print(count,'figure samples verified against the formulas.')
print('PASS')

