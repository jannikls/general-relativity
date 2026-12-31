"""Classify every printed number and check the signed data tables. Standard library only."""
import collections, csv, hashlib, re, sys, unicodedata
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path
if not __debug__:
    raise SystemExit('Verification requires assertions.')
getcontext().prec=75
here=Path(__file__).parent.resolve()
base=here.parent
records=base/'records'
def read(p):return p.read_text(encoding='utf-8')
def log(n):return read(records/(n+'.log'))
def clean(t):return unicodedata.normalize('NFKC',t).replace('−','-')
raw=clean(read(Path(sys.argv[1])))
pages=raw.rstrip('\f').split('\f')
assert len(pages)==36
for i,p in enumerate(pages[1:],2):assert p.startswith(str(i)+'\n'),(i,p[:10])
body,refs=raw.split('[1] Vishnu Jejjala,')
refs='[1] Vishnu Jejjala,'+refs
token=re.compile(r'[0-9]+(?:\.[0-9]+)*')
values={}
def allow(label,seq):
    for v in seq:values[str(v)]=label
def known(label,seq):
    for n in seq:
        assert str(n) in body,(label,n)
    allow(label,seq)
def rounded(label,x,n):
    t=f'{x:.{n}f}'
    known(label,[t.lstrip('-')])
    return t
def rational(x):return D(x.numerator)/D(x.denominator)
def check(test):
    assert test in body,test
# Elementary factors, indices, powers and dimensions. Match exact numeral tokens
# in the code and proof corpus, keeping a path and line for each lexical match.
index={}
for directory in ['multipoles','lift','tides','independent','records']:
    for path in sorted((base/directory).rglob('*')):
        if path.is_file() and path.suffix in ('.lean','.py','.log','.csv','.json'):
            for no,line in enumerate(read(path).splitlines(),1):
                for v in set(token.findall(line)):
                    if len(v)<=12 and v.isdigit() and v not in index:
                        index[v]=str(path.relative_to(base))+'#'+str(no)
for v in '00 01 02 03 07 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39'.split():
    if v in index:values[v]='formula or index (corpus token)'
def corpus(label,numbers):
    for v in numbers.split():
        assert v in index,(label,v)
        values[v]=label+' (corpus token)'
corpus('geometry','44 45 50 65 72 80 81 89 90 100 101 104 128 140 156 160 200 204 216 240 256 300 312 320 391 524 640 720 868 1748 3900 5440 10888')
corpus('quartic','108 162 464 486 2592 3215 3431 8914 15552 15863 18317 62208 80411 742805 1064449 7374719')
corpus('projection/constraints','48 52 55 58 60 63 64 78 87 96 130 208 254 325 390 489 800 815 975 1131 1216 1540 1600 1780 2000 2262 4075 4328 5476 13488 16000 54289 62640 76736 87616 114816 203125 987008 1974016 45457776 52796672 183205152')
corpus('radiation','42 47 56 57 84 171 195 224 231 329 336 436 504 540 580 836 908 1455 1545 3065 7003 18055 21885 64459')
corpus('precision/records','40 41 49 62 66 68 70 71 102 107 111 113 123 139 141 142 143 145 199 344 384 429 512 1071 3110 7396')
allow('equation or section in cited primary text','4.4 4.15 4.17 3.64 5.42 5.9 5.38 3.31 3.34 3.2 4.5 4.65 2.1 2.2 2.3 2.5 2.24'.split())
allow('publication date',['2026'])
allow('Fransen and Mayerson',['2201.03569','106','064035'])
allow('LVK observations',['250114','241011','241110','0.68','0.01','0.78','0.09','0.69','95'])
for x in ['0.68+0.01\n-0.01','0.78+0.09\n-0.09','0.69 at 95%','GW250114','GW241011','GW241110']:check(x)
allow('figure scales',['0.50','0.52','0.54','0.155','0.165','0.175','40000','80000'])
# Charge constraints and exact witness.
u,v=F(2,3),F(10,3)
N,H,P,q=4,3,5,9
X=q*(1+u+v); V=(1+u)*(1+v)
M=int((P+X)/2); dip=N*(P-X)/2; spin2=N*H*P*q*V
assert P*q==H*(P+q+1) and M==25 and dip==-80 and spin2==3900
assert N*M-dip**2/M==-156 and -2*dip*10/M==64
assert 2*spin2/M==312
period=16*q*q*u*v*q*(P+q)/(q*q+H)
known('charge identities',[period,M*M,1748-4-320,10888-8-640,2*M**5])
assert period==4320
high=4-2*D(3).sqrt()
rounded('unrestricted supremum',high,9)
rounded('matched supremum',D(2).sqrt()/8,9)
rounded('winding two',D(6)/(7*(D(7).sqrt()+2*D(2).sqrt())),9)
for a in ['0.68','0.78']:rounded('median gap',D(a)-high,4)
rounded('Euclidean separation',16/D(39).sqrt(),5)
rounded('witness spin',D(3900).sqrt()/625,9)
# Bracket midpoints are much closer than half the last displayed unit.
balls=log('alpha/moments-512')
for tag,pattern in [('running',r'corrected q/N bracket \[([0-9.]+)'),('gauge',r'ell/NK \[([0-9.]+)'),('dyonic',r'integer HPS .*? bracket \[([0-9.]+)')]:
    nums=re.findall(pattern,balls)
    assert len(nums)==2,nums
    for x in nums: rounded(tag+' bracket',D(x),6)
# Compute the three signed rows from the independent boundary solution.
bd=log('alternate/boundary')
diag=re.findall(r'diagonals k \[(-?[\d.]+), (-?[\d.]+)\]',bd)
assert len(diag)==3
scale=2*M**5
kk=[(-87616,-87616),(-F(13488,25),-F(13488,25)),(F(45457776,4075),-F(183205152,815))]
for row,(left,right),nd in zip(kk,diag,(10,12,15)):
    a,b=[rational(F(x,scale)) for x in row]
    assert abs(D(left)-a)<D('1e-19') and abs(D(right)-b)<D('1e-19')
    x=rounded('diagonal',a,nd);y=rounded('diagonal',b,nd)
    check(('+' if a>0 else '')+x+' '+y)
known('common denominator',[183205152*5])
assert F(-16,scale)==F('-8.192e-7') and F(-87616,-16)==5476
check('-8.192 ×10-7')
allow('scalar normalization',['8.192'])
contributions=[-96*325,-1540*24,-16*1216]
assert sum(contributions)==-87616
known('channel contributions',[-x for x in contributions])
for x in contributions:check(str(x))
# Compare clean interval maxima, keeping printed mantissas and exponents together.
def scientific(m,e):
    check(m+' ×10-'+str(e))
    allow('field measurement',[m,e])
for bits,items in [(256,[('2.53',68),('7.86',62),('1.04',63)]),(384,[('8.21',107),('2.31',100),('3.05',102)]),(512,[('2.20',145),('6.79',139),('8.96',141)])]:
    for worker in ('alpha','beta','arm'):
        t=log(worker+'/fields')
        cases=[s for s in t.split('\nCASE ')[1:] if s.startswith(str(bits)+' ')]
        good=[s for s in cases if 'mutated False' in s]
        assert len(cases)==12 and len(good)==8
        for key,(m,e) in zip(('bg','lin','ratio_upper'),items):
            pairs=[tuple(map(D,re.search(r'\b'+key+r' \[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',s).groups())) for s in good]
            peak=max(x+y for x,y in pairs)
            assert peak<=D(m)*D(10)**(-e)<peak*D('1.01')
            scientific(m,e)
            if bits==512 and key!='bg':
                mid=max(x for x,y in pairs)
                scientific(str(mid.scaleb(e)),e)
        assert f'precision {bits} PASS 3110' in log(worker+'/tides')
        assert f'PASS 7396 checks at {bits} bits' in log(worker+f'/moments-{bits}')
alt=log('alternate/field')
alt_cases=[x for x in ('\n'+alt).split('\ncase ') if x.startswith('512 ') and 'corrupt False' in x]
assert len(alt_cases)==12
for i,(m,e) in enumerate([('7.98',142),('1.24',143)],1):
    bounds=[re.findall(r'\[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',row.split('maxima ')[1])[i] for row in alt_cases]
    assert max(D(x)+D(y) for x,y in bounds)<D(m)*D(10)**(-e)
    scientific(m,e)
assert alt.count('zero pairs 52 of 52')==8
# Radiation table, signed phase and response normalization.
radiation=log('alternate/radiation')
for power,c in [(38,-836),(56,-908),(F(329,16),-F(3065,4)),(F(7003,336),-F(64459,84))]:
    assert 4*(-171-power)==c and str(c) in radiation
    check(str(power)+' '+str(c))
check('+908')
assert F(64459,84)-F(3065,4)==F(47,42)
check(rounded('moving-source phase',-D(64459)/84,6))
assert len(set(log('proofs/combined').splitlines()))==344
assert log('controls/run').count(' refused')==66
assert '40 of 40 mutants rejected' in log('proofs/outcomes')
assert '42 mutations rejected' in log('reconcile/breaker')
assert log('proofs/lift-verification').count('REJECTED')==41
assert log('proofs/Challenge').count('error:')==6
known('live proof controls',[40+42+41+6])
for v,name in [('4.37.1','proofs/version'),('0.9.0','alpha/run'),('3.6.0','alpha/run')]:
    assert v in log(name)
    allow('software version',[v])
# Bibliographic digits are checked per reference in citation order.
# Test the displayed groups as groups. These checks complement the lexical inventory.
compact=re.sub(r'\s+','',body)
def joined(group):
    assert group in compact,group
for group in ['(M,J)=(25,10√39)','(M2,S2)=(-156,64√39)',
              '(B,Y,L,w0)=(100,-320,5440,3900)','S3/J=868/25','100/39',
              'T=x3+104x2+(1748-4y2-320y)x+10888-8y2-640y',
              '(50,-160,300),(-20√39,0,-200√39)',
              'Q=1780,Tt=1600,Nt=975','-203125/3',
              '(-87616,-87616,-16000√39)','(13488,13488,76736√39)',
              '(45457776,-916025760,-52796672√39)',
              '(-171,-195,-231/4)','(+908,-580,-1545/14)',
              '-18055/36','-21885/224','-47/42']:
    joined(group)
for group in ['(2,-1,50) 8.359598 (1,101)','(2,-1,44) 14.560662 (1,89)',
              '2 -96 325 200/3','1 24 -1540 -800/3','0 -16 1216 200',
              'Crown 111 40','Cert 113 42','Spin 71','Numbers 49 41','Total 344 129']:
    check(group)
assert 4*F(7003,336)-4*F(329,16)==F(47,42)
assert (1600-625)*975-39*200**2 == 9*F(-203125,3)
assert 987008*2==1974016
assert '25 3900 -80 -156 32/5 868/25' in log('symbolic/scalar-exact')
for v in [81,391,204]:
    assert f'positive coefficients {v} ' in log('symbolic/scalar-binary')
for rank in ['(64, 16) joint rank 16','(128, 32) joint rank 32','(208, 63) joint rank 60']:
    assert rank in bd
assert 'PASS 199 nine-way nonempty intersections' in log('reconcile/compare')
assert '1071 exact descending solves, matched all 429 rows' in log('alternate/algebra')
for name,n in [('multipoles/lean/Crown',111),('tides/lean/Cert',113),('lift/lean/Spin',71),('lift/lean/Numbers',49)]:
    assert len(re.findall(r'^theorem ',read(base/(name+'.lean')),re.M))==n
assert log('symbolic/exact').count(' base {} linear {}')==4*52
assert log('symbolic/exact').count('KK52 exact PASS')==4
assert log('alternate/field').count('adapted 52 excluded 25')==4
floor=log('symbolic/scalar-extensions').splitlines()[0]
for a,d,b,h in [(7374719,62208,1064449,15552),(742805,2592,80411,486),
                (8914,27,3431,18),(18317,108,15863,162),(3215,108,464,27)]:
    joined(f'({a}/{d},{b}/{h})')
    assert f'{a}/{d}' in floor and f'{b}*sqrt(3)/{h}' in floor
# Equation references must resolve to a complete, consecutively numbered series.
eqs=collections.defaultdict(set)
for section,no in re.findall(r'\(([IVX]+)\.(\d+)\)',body):
    eqs[section].add(int(no))
for k,series in eqs.items():assert series==set(range(1,max(series)+1)),(k,series)
assert len(eqs)==14

meta={a:(year,t,au) for a,year,t,au in csv.reader(read(here/'literature.tsv').splitlines(),delimiter='\t')}
blocks=re.split(r'(?m)^\[(\d+)\] ',refs)[1:]
assert len(blocks)==2*len(meta)==78
def norm(t):return re.sub('[^a-z0-9]','',unicodedata.normalize('NFKD',t.lower()))
used=set()
for k,(n,s) in enumerate(zip(blocks[::2],blocks[1::2]),1):
    assert str(k)==n
    s=re.sub(r'\f\d+\n',' ',s)
    id=re.search(r'arXiv:((?:hep-th/)?\d+(?:\.\d+)?(?:v\d+)?)',s)[1]
    year,title,au=meta[id]
    assert id not in used and year in s
    used.add(id)
    assert norm(title) in norm(s),(n,norm(title),norm(s))
    for author in au.split(', '):assert norm(author) in norm(s),(n,author)
    expected=token.findall(' '.join([title,au,id,year,{'2509.08054':'2500421','2510.26931':'2500402','2201.03569v1':'106 064035'}.get(id,'')]))
    assert sorted(expected)==sorted(token.findall(s)),(n,expected,token.findall(s))
assert len(used)==39
# Every occurrence, including pagination, indices, exponents, citations and reference digits.
rows=[];bad=[]
offset=0
for page,t in enumerate(pages,1):
    for m in token.finditer(t):
        val=m[0];pos=m.start();line=t.count('\n',0,pos)+1
        left=t[:pos];right=t[m.end():]
        if page==1 and line==4:why='publication date'
        elif pos==0 and page>1:why='page'
        elif offset+pos>=len(body):why='verified bibliography'
        elif re.search(r'\([IVX]+\.$',left) and right.startswith(')'):why='equation label'
        elif re.search(r'\[[\d ,–-]*$',left) and re.match(r'[\d ,–-]*\]',right) and 1<=int(val)<=39:why='reference or index'
        else:why=values.get(val)
        if why is None:bad.append((page,line,val,t[max(pos-24,0):pos+24]))
        rows.append((page,line,pos-left.rfind('\n'),val,why))
    offset+=len(t)+1
assert not bad,bad[:25]
assert len(rows)==len(token.findall(raw))
ledger='page\tline\tcolumn\tnumber\tcheck\n'+''.join('\t'.join(map(str,row))+'\n' for row in rows)
if len(sys.argv)>2:
    Path(sys.argv[2]).write_text(ledger)
else:
    assert ledger==read(here/'tokens.tsv')
print('PASS',len(rows),'of',len(token.findall(raw)),'numeric tokens across',len(pages),'pages')
print('Signed response, scalar, spin, brackets, observations, field bounds, phase and proof controls verified')
print(len(meta),'bibliographic records reconciled')
print('Token ledger SHA-256',hashlib.sha256(ledger.encode()).hexdigest())
