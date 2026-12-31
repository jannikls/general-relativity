"""Check a Poppler extraction against the occurrence ledger and stored evidence.
Use verify.py first. Argument is a UTF-8 text file from pdftotext -raw.
"""
from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from pathlib import Path as P
import ast, re, sys
from verify import need as check, sha, ball
getcontext().prec=100
read=lambda p:P(p).read_text()
c=P('certificates')
log=lambda f:read(c/(f+'.log'))
fig='\n'.join(f.read_text() for f in P('figures').glob('*-drawing.tex'))
pat=r'\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?'
tokens=lambda s:re.findall(pat,s)
raw=read(sys.argv[1])
pages=raw.rstrip('\f').split('\f')
check(len(pages)==36,'length')
ledger=read(c/'publication/numbers.tsv').splitlines()[1:]
rows=iter(ledger)
n=0
for page,text in enumerate(pages,1):
    for i,match in enumerate(re.finditer(pat,text),1):
        row=next(rows).split('\t')
        check(len(row)==6 and row[:4]==[str(page),str(i),str(match.start()),match.group()] and row[4] and row[5],(row,match))
        n+=1
check(next(rows,None) is None and n==3431,'ledger size')
check(sha(sys.argv[1]) in read(c/'publication/results.txt'),'extraction digest')
print('PASS',n,'number occurrences with matching spelling and position')
# Verify the coefficient enclosures and the printed decimals at both precisions.
verified={}
def record(v,key):
    check(v in tokens(raw),('missing',v))
    verified[v]=key
old=log('arm/old_trial')
for tag,val in [('constant','2.62720061695649'),('linear','14.2622332976696'),('quadratic','-39.7951869048300'),('horizon','0.499999027658241'),('scaled_bulk','-0.16498630199595255')]:
    a=D(val)
    for lower,upper in ball(old,tag):
        check(lower.quantize(a)==a==upper.quantize(a),(tag,a,lower,upper))
    check(val.replace('-','−') in pages[16],('signed decimal',val))
    record(val.strip('-'),'trial enclosure and rounding')
for lo,hi in ball(old,'scaled_bulk'):
    check(D('-.16498630199595254986')<lo<=hi<D('-.16498630199595254985'),'truncation')
    check('−0.16498630199595254985' in pages[16] and '−0.164986' in pages[17],'minus')
for v in ['0.16498630199595254985','0.164986']:record(v,'trial enclosure prefix')
for lo,hi in ball(old,'trial_root'):
    check(D('.49245103939055070')<lo<=hi<D('.492451039390551'),'ceiling')
    check(lo.quantize(D('0.000001'))==hi.quantize(D('0.000001'))==D('0.492451'),'upper figure')
for v in ['0.49245103939055070','0.492451039390551','0.492451']:record(v,'positive trial root')
check(D('0.25000095367431640625')==D(1)/4+D(2)**-20 and D('0.25000095367431640625').quantize(D('0.000001'))==D('0.250001'),'widened')
check('cap=quarter+rat(1,1048576)' in read('checks/widen.py') and log('extended').count(sha(c/'arm/256.tree'))==2,'extended cover')
for v in ['0.25000095367431640625','0.250001']:record(v,'widened endpoint')
check(old.count('q=1/256 kappa=2^-50 x=65536 omega=499/1000 m=1 l=1 spin=1')==2,'input')
record('0.499','trial frequency 499/1000')
curve=[list(map(float,row.split())) for row in read(c/'independent/profile.tsv').splitlines()[1:]]
pairs=re.findall(r'^\((\d+\.\d+),(\d+\.\d+)\)$',read('figures/trial-drawing.tex'),re.M)
check(len(curve)==len(pairs)==129,'plot')
for (t,s),(x,y) in zip(curve,pairs):
    check(abs(42+26*(t-8)-float(x))<1e-5 and abs(207+360*s-float(y))<1e-6,'plot data')
check(curve[64]==[16.,float('-.16498630199595254985')],'marked point')
for v in ['0.1','0.2','0.3','25,000','50,000']:
    check(v in fig,'plot axis')
    record(v,'vector axis')
# Verification of computed margins and finite challenge summaries.
floors='0.0144 1.99 5.53 5.72 29.26 3.99 0.236 0.486 13.46 15.58'.split()
for h in ['arm','linux-a','linux-b']:
    cv=log(h+'/cover')
    lows=[(float.fromhex(x),int(b),int(s)) for b,s,x in re.findall(r'sign=(-?\d+) slab=(\d+).*?lower_down=(\S+)',cv)]
    check(len(lows)==36 and min(lows)[1:]==(1,2) and '%.3g'%min(lows)[0]=='4.84e-06','lowest slab')
    branches=re.findall('branch=(.) .*?margin_down (.+)',log(h+'/certify'))
    check(len(branches)==4,h)
    for b,row in branches:
        vals=list(map(float.fromhex,row.split()))
        check(len(vals)==10 and all(a>float(k) for a,k in zip(vals,floors)),h)
        if b=='2':check(vals[0]>.0468,h)
for bits in ('256','512'):
    boxes=log('independent/boxes-'+bits)
    tests=[ast.literal_eval(a) for a in re.findall(r'\(diagnostic\) (\[.*\])',boxes)]
    check(len(tests)==2 and tests[0][0]>.01797 and tests[1][0]>.04682,'independent boxes')
    logrow=log('independent/points-'+bits)
    errors=ast.literal_eval(logrow.split('column error bounds ')[1].splitlines()[0])
    check(len(errors)==8 and max(errors)==errors[5] and '%.10e'%max(errors)=='2.3938213042e-58' and max(errors)<2.394e-58,'point errors')
    check('160 tuples, 37 outer, interior p samples 27' in logrow,'cases')
for v in floors+['0.0468','0.01797','0.04682','4.84']:record(v,'directed or diagnostic margin')
bulk=log('independent/bulk')
check('%.7f'%min(map(float,re.findall(r'min,m,omega,x,D,k \(([^,]+),',bulk)))=='0.0557882','sample')
check(float(log('independent/mixed').split()[-1])<4e-55,'mixed')
check(max(ast.literal_eval(log('independent/coeff').split('PASS ')[1]))<3.191e-55,'coefficient comparison')
for v in ['0.0557882','2.3938213042','2.394','3.191']:record(v,'independent numerical diagnostic')
for s in ['2.3938213042·10−58','2.394·10−58','3.191·10−55','4·10−55','4.84·10−6','3·1014','1282(1+Ω)2','Γ≤−δ','Γ≥δ','256/δ2','21024δ−8','exp(S24','10−6τ','Ω≥8/δ','j≤Ω/4','Θ≤4Ω2','Ω≥16']:
    check(s in re.sub(r'\s','',raw),('formula',s))
print('All witness, margin, threshold and diagnostic values checked')
# Recompute the aggregate figures directly from the partition encodings.
cnts=defaultdict(Counter)
tree=read(c/'arm/256.tree').splitlines()
for line in tree:
    sign,slab,seed,s=line.split()
    cnts[int(sign)].update(s)
lowtested=[]
rawflat=' '.join(raw.split())
for label,k in [('Co-rotating',1),('Counter',-1),('Axial',0),('Total',None)]:
    a=cnts[k] if k is not None else sum(cnts.values(),Counter())
    counts=a['N'],a['A'],a['X'],a['N']+a['A']
    check(label+' '+' '.join(format(n,',') for n in counts) in rawflat,(label,counts))
    for n in counts: record(f'{n:,}','low tree partition')
    lowtested.append(counts[-1])
record(f'{sum(lowtested[:2]):,}','nonaxial subtotal')
record(f'{len(tree):,}','low roots')
forest=read(c/'arm/256.forest').splitlines()
ct=Counter(int(s.split()[0]) for s in forest)
check(ct==Counter({0:32*8**3,2:16*8**3}),'grid')
for n in [ct[0],ct[2],len(forest),10*len(forest),32*8**2,16*8**2]:
    record(f'{n:,}','closed grid and face counts')
for n in [5*256,160*8]:record(f'{n:,}','angular cells or pointwise values')
for n in [sum(map(int,re.findall('zero-frequency tests ([0-9]+)',bulk))),sum(map(int,re.findall(r'points \d+ tests (\d+)',bulk)))]:
    record(f'{n:,}','direct current samples')
check(sum(map(int,re.findall(r'points (\d+) tests',bulk)))-a['A']==270,'additional trials')
check('positive minors 63' in log('independent/angular') and '(38, 1, 0)' in log('independent/angular'),'angular arithmetic')
check('PASS 14 whole-range rational checks' in log('independent/tail_bounds'),'tails')
check('244 points 732 comparisons' in log('independent/mixed'),'mixed')
check('128 physical points, 10 coefficients' in log('independent/coeff'),'physical')
check('PASS 160 tuples, 37 outer' in log('independent/points-256'),'points')
check('arm64' in log('arm/cover') and all('x86_64' in log(h+'/cover') for h in ('linux-a','linux-b')),'arch')
check(set(sum([re.findall(r'FLINT=(\S+)',log(h+'/cover')) for h in ('linux-a','linux-b','arm')],[]))=={'3.0.1','3.6.0'},'flint')
for dep in ('3.0.1','3.6.0','4.37.1'):
    check(dep in raw,dep)
    record(dep[:-2],'tool version')
check('version 4.37.1' in log('formal/low/audit') and 'version 4.37.1' in log('formal/bands/result'),'Lean')
check('positive theorems 105' in log('formal/low/result') and '128 theorem checks, 48 closed disproofs, 48 live rejections' in log('formal/bands/result'),'formal')
check('All 8 target blocks rejected' in log('formal/low/extra') and 'live rejections 34' in log('formal/low/result'),'low negative counts')
check('PASS four parametric failures' in log('formal/bands/extra') and log('formal/bands/extra').count('⊢ False')==6,'further checks')
check(all(s in rawflat for s in ['105 and 128 named','All 233','altered coefficients 34','with witnesses 8','specified lines 48','those statements 48','energy tests 10','disproofs 148','100 are live rejections and 48']),'formal totals')
check(105+128==233 and 34+8+48+4+6==100 and 100+48==148,'formal totals')
check(3*10**14*(1+1/16)*(1+1/16+320**2)<2**66,'low angular cost')
check(33792==1024+65536//2 and 100**2==10**4 and 4**3*6*3==1152,'derived integer constants')
print('Forest, checks, versions, totals and cardinalities reconciled')

