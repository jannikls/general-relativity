"""Check the Poppler layout extraction and produce a token-by-token concordance.

Use from the record root with the extraction and the unpacked paper source
directory as arguments. Redirect standard output to a new TSV file.
"""
from pathlib import Path
import re,sys
from fractions import Fraction as Q
from collections import Counter
import independent as ind
if not __debug__: raise SystemExit('Python assertions must be enabled')
raw=Path(sys.argv[1]).read_text()
paper=Path(sys.argv[2])
tex=(paper/'manuscript.tex').read_text()
bib=(paper/'references.bib').read_text()
e=Path('evidence')
log=(e/'verification.log').read_text()
rep=(e/'replication.log').read_text()
proof=(e/'lean.log').read_text()+(e/'extra.log').read_text()+(e/'formal-extra.log').read_text()
exact=(e/'exact.log').read_text()
bounds=ind.readall()
assert len(bounds)==308
assert len(re.findall(r'^DATA .*table-check reject independent reject',log,re.M))==14
assert len(re.findall(r'^CPP .*rejected at both precisions',log,re.M))==10
assert len(re.findall(r"^'.*' depends on axioms: \[propext, Classical.choice, Quot.sound\]",proof,re.M))==63
assert len(re.findall(r'^(?:EXTRA )?REJECT ',proof,re.M))==28
assert rep.count('matches (296)')==rep.count('matches (7)')==6
assert rep.count('matches (2 x 5)')==3
assert 'PASS 308/308' in log and 'additional rational spot checks 708' in exact
assert len([k for k in bounds if re.fullmatch(r'cap\d+_(lo|hi)',k)])==202
assert 'PASS numerical verification' in log
for k,q in zip(('a','b','c','f','A','C'),('1/120','1/4480','1/80640','1/1013760','221/26880','1/4608')):
    l,u=bounds[k]
    assert l<=Q(q)<=u and q.split("/")[1] in tex
for b in ('81/8','567/64','25/16','485/256'):
    assert 'minimum '+b+'\n' in exact and b in raw
def scales(pair,a,b=0):
    return tuple(sorted(Q(a)*z+b for z in pair))
def exactpair(q):return Q(q),Q(q)
numbers={}
def certify(key,pair,places,mode='prefix',exponent=0):
    scale=10**places
    def formatted(q):
        p=q*scale
        n={'prefix':int(p),'nearest':round(p),'up':-(-p//1),'exact':int(p)}[mode]
        if mode=='exact':assert p==n
        a,b=divmod(abs(n),scale)
        return ('−' if n<0 else '')+str(a)+('.'+str(b).zfill(places) if places else '')
    lo,hi=scales(pair,Q(10)**(-exponent))
    num=formatted(lo)
    assert num==formatted(hi),(key,num,formatted(hi))
    assert num in raw,(key,num)
    if exponent:
        assert re.search(re.escape(num)+r'(?: \. \. \.)?(?: ×)? 10−'+str(-exponent)+r'\b',raw),key
    token=num.lstrip('−')
    desc=key+' '+mode
    if exponent:desc+=' e'+str(exponent)
    numbers.setdefault(token,[]).append(desc)
    return num
for key,exp in [('K64_wide',-6),('K64_narrow',-5),('K64_difference',-5),('H120_difference',-5)]:
    v=certify(key,bounds[key],15,exponent=exp)
    assert raw.count(v)==(2 if key=='K64_difference' else 1)
l,u=bounds['K64_difference']
assert -1745<l*10**8<=u*10**8<-1744
assert l<=Q(re.search(r'J64 finite sign (.*)',exact)[1])<=u
# The normalization of the capped endpoint uses a Machin enclosure for pi.
pi=16*ind.atan(5)-4*ind.atan(239)
l,u=bounds['cap_Bmax']
norm=ind.I(l,u)/(100*(4*pi)**2)
certify('zero-cubic normalization',(norm.l,norm.r),20)
certify('published rounding',(norm.l,norm.r),3,'nearest')
for key,d in [('S',23),('cap_M4_factor',10),('k16_X',11),('k16_alpha3',11),('scale_factor',11),('rho4',18),('rho0',18),('X',15),('B',15),('alpha3',15)]:
    certify(key,bounds[key],d)
certify('raw equal',scales(bounds['rho0'],2),18)
certify('opposite contraction',scales(bounds['rho4'],-2,1),7)
certify('equal contraction',scales(bounds['rho0'],-2,1),7)
certify('crossing residual',scales(bounds['rho4'],-4*1600*9*Q(63,384)),10)
assert 'P=P3 residuals exactly zero' in log
for beta,mid,width in re.findall(r'^beta (\d+) residuals .* mix (\S+) width<= (\S+)',log,re.M):
    # The independent log prints 40 significant digits. Pad for rounding.
    pair=Q(mid)-Q(1,10**38),Q(mid)+Q(width)+Q(1,10**38)
    exp,d={'4':(-13,8),'20':(-9,8),'200':(0,11)}[beta]
    certify('mix beta '+beta,pair,d,'nearest',exp)
assert len(re.findall('^beta ',log,re.M))==3
for key in ('cap_alpha3','cap_Bmax'):certify(key,bounds[key],3,'up')
xc=Q(1600*9,5)
assert bounds["cap_Xmax"][0]<=xc<=bounds["cap_Xmax"][1]
certify("cap_Xmax",exactpair(xc),0,"exact")
for k in (8,12,16,20,24,32,48,64):
    code='k'+str(k)+'_'
    a,b=[certify(code+j,bounds[code+j],3,'up') for j in ('alpha3','B')]
    v=Q(12800,2**k)
    l,u=bounds[code+'eta']
    assert l<=v<=u
    if k<=32:eta=certify(code+'eta',exactpair(v),max(0,k-9),'exact')
    if k>=32:
        eta='25/2'+str(k-9)
        assert v==Q(25,2**(k-9))
    assert re.search(r'^\s*'+r'\s+'.join(map(re.escape,[str(k),eta,a,b])),raw,re.M),code
for x,b in ind.gaps:
    key=f'X{x}_B{b}'
    lo=certify(key,bounds[key],12)
    hi=certify(key,bounds[key],12,'up')
    assert Q(lo)<bounds[key][0]<=bounds[key][1]<Q(hi)
    edge=re.search('gap '+key+r' .* limiting edge (\w+)',log)[1]
    assert re.search(r'^\s*'+r'\s+'.join(map(re.escape,[str(x),str(b),lo,hi,edge])),raw,re.I|re.M)
for i in range(3):
    prefix='point'+str(i)+'_'
    row=[certify(prefix+'slack after D',scales(bounds[prefix+'lower_slack'],1,-int(i==2)),6,'nearest')]
    row.extend(certify(prefix+s,bounds[prefix+s],d,'nearest') for s,d in [('vertical_ratio',8),('tip_distance',6)])
    assert re.search(r'\s+'.join(map(re.escape,row)),raw)
for s in ('296 1776','7 42','5 30','308 1848'):
    assert re.search(r'\s+'.join(s.split()),raw)
assert '3.0.1' in rep and '3.6.0' in rep and '4.37.1' in proof
arx=set(re.findall(r'arXiv:(\d+\.\d+)',bib))
assert len(arx)==17 and arx==set(re.findall(r'arXiv:(\d+\.\d+)',raw))
assert all(x in raw for x in ('4.37.1','3.0.1','3.6.0','31, 2026','32.5/s','32.52'))
assert raw.count('−1.744288593892444')==2
# Structural material is checked separately from measured quantities.
pages=raw.rstrip('\f\n').split('\f')
assert len(pages)==32
tokens=r'\d+(?:\.\d+)*'
counts=Counter()
lines=['page\tline\tcolumn\ttoken\tbasis']
# Joined glyphs in this Poppler layout, including subscripts, powers and fractions.
joins={'204':'m squared subscript 04','223':'2^23','239':'2^39','255':'2^55','1812':'181^2','32.52':'32.5 squared','02':'epsilon_0 squared','65':'6^5','94':'9/4 or 9^4','01':'k_01','04':'channel 04'}
meta=set('4.3 5.2 5.3 6.7 2.32 2.41 2.43 4.35 4.46 4.49 6.13'.split())
assert all(x in tex for x in meta)
fig=set('0.25 0.5 0.75 1.5 60 72 90 96 300 600 2000 3000 4000 5000'.split())
integers=set(re.findall(tokens,tex))
# Check the printed rational factors by direct integration and compare the
# nontrivial integer scales with the test definitions and counts.
j=[(1-Q(1,2**(i-1)))/(i-1) for i in range(3,7)]
assert j==list(map(Q,('3/8','7/24','15/64','31/160')))
assert 1600*j[3]==310 and 1600*j[2]==375 and 1600//2==800
assert 16*9==144 and 4*144==576 and 20**2-50*20+596==-4
assert 4*Q(85,4)/Q('32.5')**2<Q(1,10) and (120*ind.h)**2<2*181**2
assert Q(37,4608)<Q(221,26880)<Q(38,4608)
assert Q(1,4480)==Q(18,80640)
assert re.search(r'−1745 < 108 ∆K < −1744',raw)
assert 'uncapped J B X D 32768 20000 10000 1000' in log
assert 'negative even spins in cutoff figure [32, 34,' in log
assert 'J=32768' in Path('tests/escape_test.py').read_text()
assert 'i<150' in Path('src/gap.cpp').read_text()
assert 'k<=108' in Path('src/verify.cpp').read_text()
assert len(re.findall(r'^theorem ',Path('src/Moments.lean').read_text(),re.M))==52
assert len(re.findall(r'^theorem ',Path('src/Escape.lean').read_text(),re.M))==11
assert len(re.findall(r'^# bits=(256|512) ',rep,re.M))==18
assert '16' in tex and Q('0.01')==ind.g
assert '0.01' in tex and Q(16,ind.g)==1600
assert not re.search(r'\?\?',raw)
indices={}
for path in ('src/Moments.lean','src/Escape.lean','src/verify.cpp','src/escape.sh',
             'src/gap.cpp','src/band.cpp','src/exact.py','tests/independent.py',
             'tests/escape_test.py','figures/draw.py','evidence/exact.log'):
    for number in set(re.findall(tokens,Path(path).read_text())):
        indices.setdefault(number,[]).append(Path(path).name)
def integer_basis(s,page,n,line):
    if s=='12' and page in (5,8,11,15,16,24):
        if any(c in line for c in ('Wh (','dh =','G (r )','k (y)','k01','Tb =')):
            return 'typeset one half'
    if page==11 and s=='23' and 'G (r )' in line:return 'typeset three halves'
    if page==11 and s=='31' and 'w(t)' in line:return 'typeset one third'
    if page==20 and s=='64' and '65 · 10/64' in line:return 'typeset 6^4'
    if s in ('2026','31') and page==1:return 'publication date'
    if s in ('310','375','800','144','576','596','1744','1745','1600','37','38'):
        return 'exact derived integer'
    if s in indices:return 'integer or index in source and '+','.join(indices[s][:2])
    if s not in ('13','14','23','179','399','127','108','199','41','85'):
        raise AssertionError(('unregistered integer',page,n,s,line))
    return 'source index or series endpoint'
bibliography=set(re.findall(tokens,bib))
# The source is paired with an independently sealed register of all positions.
for page,content in enumerate(pages,1):
    if page>1:assert content.strip().split()[0]==str(page)
    for n,line in enumerate(content.split('\n'),1):
        for m in re.finditer(tokens,line):
            s=m[0]
            prev=line[:m.start()]
            if n==1 and page>1 and not prev.strip():why='page folio'
            elif s in numbers:why='certificate '+', '.join(numbers[s])
            elif s in arx or s in bibliography and page==32:why='bibliographic record'
            elif s in meta:why='cited equation or section'
            elif s in ('4.37.1','3.0.1','3.6.0'):why='software transcript'
            elif s in joins:why='typeset '+joins[s]
            elif s in fig and page in (14,22,26):why='figure scale or ticks'
            elif re.search(r'\([IVX]+\.$',prev):why='equation counter'
            elif prev.endswith('[') and int(s)<=18:why='reference counter'
            elif s=='0.01':why='g = 1/100'
            elif s=='32.5':why='Hurwitz tail origin'
            elif s in ('1776','1848','296','308','301','202','101','708','63','52','28','14','42') and page>=28:why='verification counts or labels'
            elif s in ('105','108') and ('Signed difference' in line or '∆K' in line):why='typeset power of ten'
            elif s in integers and s.isdigit():why=integer_basis(s,page,n,line)
            elif s.isdigit() and 1<=int(s)<=18 and re.search(r'(Theorem|Lemma|Proposition|Fig\.)\s*$',prev):why='generated cross-reference'
            else:raise ValueError((page,n,s,line))
            counts[why.split()[0]]+=1
            lines.append(f'{page}\t{n}\t{m.start()+1}\t{s}\t{why}')
assert sum(counts.values())==len(re.findall(tokens,raw))
assert not set(numbers).difference(re.findall(tokens,raw))
result='\n'.join(lines)+'\n'
target=e/'print-values.tsv'
if target.is_file():assert result==target.read_text(),'difference from reference token register'
print(result,end='')
print('PASS',len(lines)-1,'of',sum(counts.values()),'tokens,',len(set(re.findall(tokens,raw))),'distinct,',dict(counts),file=sys.stderr)
