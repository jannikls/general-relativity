"""Check the Poppler raw extraction on stdin, including all table digits and signs."""
if not __debug__:
    raise SystemExit("Disable Python optimization for these checks.")
import re,sys,json
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
def read(n): return Path(n).read_text(encoding="utf-8")
def require(value,msg):
    if not value: raise ValueError(msg)
raw=sys.stdin.read().replace('−','-')
pages=raw.rstrip('\n\f').split('\f')
require(len(pages)==34,'page count')
compact=re.sub(r'\s+','',raw)
def see(s): require(re.sub(r'\s+','',s) in compact,s)
def record(f,s): require(s in read(f),(f,s))
def ball(s):
    v,r=s.split('+/-')
    v,r=Q(v.strip() or '0'),Q(r)
    require(r>=0,s)
    return (v-r,v+r)
def rounded(s,interval):
    half=Q(1,2*10**len(s.split('.')[1]))
    return Q(s)-half<interval[0]<=interval[1]<Q(s)+half
def upward(s,power,interval):
    scale=Q(1,10**int(power))
    top=Q(s)*scale
    return top-scale/1000<interval[0]<=interval[1]<top
# Compare the entire signed table in mode order with the public certificates.
doc=read('TWO_CENTER_AND_DOUBLE_BUBBLE.md').replace('−','-')
modes={}
for a,b,val in re.findall(r'^\| \((\d),(\d)\) \| (\[.*?\]|0) \|$',doc,re.M):
    modes[a+b]=val.strip('[]').split(', ') if val!='0' else ['0','0']
printed=re.findall(r'^(\d) (\d) ([-.\d]+) ([-.\d]+) (Energy|Polynomial|Algebraic)$',raw,re.M)
require(len(modes)==len(printed)==10,'ten rows')
require([(a+b,[lo,hi]) for a,b,lo,hi,_ in printed]==list(modes.items()),'response table')
exact={str(l)+str(m) for l,m,_ in map(json.loads,read('src/even.jsonl').splitlines())}
require(exact=={a+b for a,b,lo,hi,kind in printed if kind!='Energy' and lo==hi=='0'},'exact modes')
for ab in exact:
    record('logs/independent.log',ab[0]+' '+ab[1]+' regular parity zero')
    for machine in ('arm','x86a','x86b'):
        require(read('logs/'+machine+'.log').count('('+ab[0]+', '+ab[1]+') exact coefficient residual zero, parity K=0')==2,ab)
parts={'11':('1','4','0'),'21':('y','4/3','-23/11520'),
       '31':('y2 -1/5','32/75','151/2016000'),'33':('1','32/5','-2673/224000')}
energy=re.findall(r'^\((\d),(\d)\) (0\.\d+) (\d\.\d+) ×10-(\d+) (\d\.\d+) ×10-(\d+) ([+-])$',raw,re.M)
require(len(energy)==4 and {a+b for a,b,*_ in energy}==set(parts),'energy table')
approved={}
for a,b,ef,g,p,width,q,sign in energy:
    ab=a+b
    harmonic,D,F=parts[ab]
    see('('+a+','+b+') '+harmonic+' '+D+' '+F)
    record('logs/fp.log','FP '+a+' '+b+' '+F+'\n')
    lo,hi=modes[ab]
    require((sign=='-' and Q(hi)<0) or (sign=='+' and Q(lo)>0),ab)
    count=0
    for log in sorted(Path('logs').glob('*.*trial'))+sorted(Path('logs').glob('*.native')):
        for line in log.read_text().splitlines():
            if not line.startswith('MODE '+ab+' '): continue
            fields={k:ball(v) for k,v in re.findall(r'([A-Z_]+) \[([^\]]+)\]',line)}
            for k,truth in (('FP',Q(F)),('D',Q(D))):
                require(fields[k][0]<=truth<=fields[k][1],(ab,k))
            require(Q(lo)<fields['K_LO'][0]<fields['K_HI'][1]<Q(hi),(ab,'endpoints'))
            require(rounded(ef,fields['E_LO']),(ab,'energy',ef))
            require(upward(g,p,fields['E_GAP']),(ab,'gap',g))
            require(upward(width,q,fields['WIDTH']),(ab,'scale',width))
            count+=1
    require(count==16,ab)
    for val in (lo,hi,ef,g,width): approved[val.lstrip('-')]='interval '+ab
    record('logs/intersection.log',ab+' all 22 K and energy enclosures intersect.')
for s in ('-0.02325599353447','0.000059'): see(s)
require(rounded('-0.02325599353447',tuple(16*Q(x) for x in modes['21'])),'mass quadrupole')
gap=ball(re.search(r'energy upper \[([^]]+)\]',read('logs/fp.log'))[1])
require(gap[1]<Q('0.000059'),'coarse energy')
approved.update({'0.02325599353447':'16 K21','0.000059':'small trial energy'})
# Exact controls, pole weights, normalization, subtraction and translation.
for s in ('-3b3s2(1-λ2)/20','-6/5,-9/10,0,0.', '5βww+4v-2=0','432n2','K31>0andK21<0'):
    see(s)
record('logs/independent.log','controls [(0, -6/5), (1/2, -9/10), (1, 0), (-1, 0)]')
require([-Q(3*8,20)*(1-x*x) for x in (0,Q(1,2),1,-1)]==[Q(-6,5),Q(-9,10),0,0],'couplings')
t=2
d=Q(4,t*(t*t-1))
m,n=[Q(9*t+i*(3*t*t+4),2*(3*t*t+1)) for i in (-1,1)]
M=m+n
k=-(d/M)**4/16
eta=4*m*n/M**2
see(f'd={d},m1={m},m2={n},')
see(f'M={M},d/M={d/M},')
see(f'2={k}.')
see(f'{eta},whereas')
see('='+str((1/eta).numerator)+str((1/eta).denominator)+'.(IX.15)')
record('logs/independent.log',f'mid/CM {1/eta} k at t=2 {k}')
contact=Q(re.search(r'fixed-pole contact (\S+)',read('logs/independent.log'))[1])
see('='+str(contact.numerator)+str(contact.denominator)+',')
see('/8='+str(-M*d**4/8))
derivative=1+3*(Q(1,3)-4)/Q(13,3)
see('='+str(derivative)+'.')
require(4/derivative==Q(-13,5),'equal amplitude')
for ab,cn,cd in [('1',44,8),('2',119,40)]:
    see(f'U{ab} {cn} {cd}')
    for count in (cn,cd):
        for i in (1,-1):record('logs/bw.log',f'positive patch {i} terms {count} ')
# Count proof names in the accepted sources, then bind the printed counts to them.
counts={p.stem:len(re.findall(r'^theorem ',p.read_text(),re.M)) for p in Path('lean').glob('*.lean')}
values=[sum(v for k,v in counts.items() if k.startswith('Radial')),counts['Cap']+counts['Sources'],
        counts['Minors'],counts['Full'],counts['Physics'],counts['Breaker']]
require(sum(values)==sum(counts.values())==99,'declarations')
for label,value in zip(('Magnetic jet identities','Endpoint and leading terms','Minors and Laplace expansion',
    'Determinant and removal lemmas','Auxiliary physical identities','Resonant recurrence and signs','Total'),values+[99]):
    see(label+' '+str(value))
for s in ('24 + 62 = 86','Lean 4.37.1 checked 99','256 and 512 bits','Python-FLINT 0.9.0','FLINT 3.6.0 and 3.0.1'):
    see(s)
record('logs/live.log','PASS 99 reports, 24 archived mutations and 62 independent mutations')
for pre,total in (('Bad',24),('Attack',62)):
    require(sum(map(int,re.findall('^'+pre+r'\w+.lean proof failures (\d+)',read('logs/live.log'),re.M)))==total,pre)
for ver,f in [('4.37.1','live.log'),('0.9.0','arm.log'),('3.6.0','arm.native'),('3.0.1','x86b.native')]:
    record('logs/'+f,ver)
    approved[ver]='tool version'
# Bibliographic and typographical numbers are distinguished from scientific data.
bib=read('references.bib')
refs=re.findall(r'url=\{https://arxiv.org/abs/([^}]+)',bib)
require(len(refs)==30 and Counter(refs)==Counter(re.findall(r'arXiv:([\d./a-z-]+)',raw)),'bibliography')
for identifier in refs:
    see('arXiv:'+identifier+' (20'+identifier.split('/')[-1][:2]+')')
for num in ('5.4','5.18','5.21','2.16','2.18','4.22','4.14','4.15','2.7','2.5'):
    see(num)
    approved[num]='primary source locator'
for s in ('[31] F. Johansson','66, 1281–1292 (2017)','December 31, 2026'):see(s)
# Cover each extracted occurrence, including repeated numbers and figure text.
token=re.compile(r'[0-9]+(?:\.[0-9]+)*')
bydoc={}
# The same small integer often denotes different powers in different sections.
# Prefer witnesses local to the section, then use the global evidence vocabulary.
topics=[
(1,1,['BREAKER.md','TWO_CENTER_AND_DOUBLE_BUBBLE.md']),
(2,12,['SUGRA_MAGNETIC_ZERO_LOVE.md','logs/families.log','src/tensor.py','src/electric.py','src/rank.py']),
(13,14,['BREAKER.md','src/breaker.py','logs/independent.log','logs/rank.log']),
(15,21,['TWO_CENTER_AND_DOUBLE_BUBBLE.md','logs/bw.log','logs/metric_tail.log','checks/geometry.py']),
(22,25,['src/even.jsonl','TWO_CENTER_AND_DOUBLE_BUBBLE.md','checks/geometry.py']),
(26,30,['PROOF.md','src/moments.py','src/fp_check.py','checks/rods.cpp']),
(31,32,['logs/live.log','PROOF.md','logs/intersection.log','logs/arm.log','checks/rods.cpp'])]
local={}
for begin,end,files in topics:
    for name in files:
        for value in token.findall(read(name)):
            for page in range(begin,end+1):local.setdefault((page,value),name)
for name in ['SUGRA_MAGNETIC_ZERO_LOVE.md','TWO_CENTER_AND_DOUBLE_BUBBLE.md','PROOF.md',
        'BREAKER.md','logs/independent.log','logs/families.log','logs/bw.log','logs/rank.log',
        'src/even.jsonl','checks/rods.cpp','logs/live.log','logs/metric_tail.log','logs/fp.log',
        'logs/intersection.log','logs/arm.log','logs/arm.native','src/rank.py','src/breaker.py']:
    for n in token.findall(read(name)): bydoc.setdefault(n,name)
for n in ('04','00','11','20','21','22','24','30','31','32','33','42','44'):
    bydoc[n]='matrix or harmonic indices'
for n in ('86','99','62','24','16','19'): bydoc[n]='live proof counts'
bydoc['75']='Wronskian 32/75 checked by native balls'
bydoc['50']='rod junction page'
bydoc['25']='squared angular scale'
bydoc['100']='trial size 4 times 5 squared'
bydoc['196']='trial size 4 times 7 squared'
bydoc['22']='combined run count or index'
bibnums=set(token.findall(bib))
out=['page\tordinal\toffset\ttoken\tevidence']
unknown=[]
for page,txt in enumerate(pages,1):
    if page>1:require(txt.startswith(str(page)+'\n'),('pagination',page))
    tags={}
    for pattern,label in [(r'\([IVX]+\.[0-9]+\)','equation number'),(r'\[\d+(?:[ ,\n–-]+\d+)*\]','reference number')]:
        for seg in re.finditer(pattern,txt):
            for m in token.finditer(txt,*seg.span()):
                require(1<=int(m[0])<=31,(page,m[0],label))
                tags[m.start()]=label
    for idx,match in enumerate(token.finditer(txt),1):
        n=match[0]
        if match.start()==0 and page>1: source='pagination'
        elif match.start() in tags: source=tags[match.start()]
        elif page>=33 and n in bibnums: source='references.bib'
        elif page==1 and n in ('31','2026'):source='date'
        elif n in approved:source=approved[n]
        elif (page,n) in local:source=local[page,n]
        elif n in bydoc:source=bydoc[n]
        else:
            unknown.append((page,n,txt[max(0,match.start()-16):match.end()+12]))
            continue
        out.append(f'{page}\t{idx}\t{match.start()}\t{n}\t{source}')
require(not unknown,unknown[:16])
ledger='\n'.join(out)+'\n'
require(len(out)-1==len(token.findall(raw)),'coverage')
if sys.argv[1:]==['--ledger']:
    sys.stdout.write(ledger)
else:
    require(ledger==read('logs/numbers.tsv'),'ledger mismatch')
    print(f'PASS {len(pages)} pages, {len(out)-1}/{len(out)-1} numeric tokens, 10 modes, 4 energy rows, 30 arXiv records')
