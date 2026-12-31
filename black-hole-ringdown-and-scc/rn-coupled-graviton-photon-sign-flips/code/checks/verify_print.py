"""Verify pdftotext -raw numbers. Run from the release root, with assertions enabled."""
from contextlib import redirect_stdout
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import io, re, sys, hashlib
if not __debug__:
    raise SystemExit('Enable assertions')
p=Path
with redirect_stdout(io.StringIO()):
    import compare as c
text=p(sys.argv[1]).read_text().replace('−','-')
src=p(sys.argv[2]).read_text()
bib=p(sys.argv[3]).read_text()
num=re.compile(r'[0-9]+(?:\.[0-9]+)*')
def nums(s): return num.findall(s)
pages=text.rstrip().split('\f')
assert len(pages)==32
for i,s in enumerate(pages[1:],2):
    assert s.startswith(str(i)+'\n')
assert not re.search(r'[^\x00-\x7F]', ''.join(t for t in text if t.isnumeric()))
assert text.startswith('Tail-bounded') and 'Jannik Schilling' in text
assert src.count(r'\author{')==1
assert r'\author{Jannik Schilling}' in src
assert '???' not in text and '??' not in text
compact=re.sub(r'\s','',text)
assert compact.count('-59/(5544π2)')>=2
assert 'TU,cvu' not in compact
assert '9×10-11' in compact and '9/1011' in compact
assert '4096=4·210' in compact and '103π2' in compact
assert '62848' in compact and '3968+15872' in compact
assert (F(62848,2079)+F(3968+15872,1485))/4096==F(59,5544)
a,b,g=F(1,504),F(1,480),F(1,264)
assert (12*a+15*b+3*g)/9==F(491,66528)
assert (5*b+5*g)/9==F(31,9504)
assert (12*a+20*b+8*g)/9==F(59,5544)
for tok in ('I5=1504','I7=1480','I9=1264','491/66528','31/9504','59/5544'):
    assert tok in compact, tok
modes=list(c.cases)
data={q:c.get(q,c.orig,c.tail) for q in modes}
assert len(c.allorig)==885 and c.tighter==883 and c.hits==882
assert len(c.mp)==90 and c.hits-len(c.mp)==792
assert len(c.orig)==125+9 and sum(map(len,c.newedges.values()))==407
assert c.bits=={256:338,512:544}
assert len(c.other)==15 and len(c.ss)==9
assert len(p('SHA256SUMS').read_text().splitlines())==180
assert sum(len(p('data',w+'.tsv').read_text().splitlines())-1+len(p('data/additional',w+'.tsv').read_text().splitlines()) for w in ('seriesA','seriesB','seriesC'))==90
assert sum(len(p('data/moments-'+w+'.log').read_text().splitlines()) for w in ('seriesA','seriesB','seriesC'))==6
assert len(re.findall('^theorem ',p('src/RN.lean').read_text(),re.M))==44
assert 'sorry' not in p('src/RN.lean').read_text()
assert p('logs/lean.log').read_text().count('[propext, Classical.choice, Quot.sound]')==44
assert p('logs/mutants.log').read_text().count('rejected ')==12
assert p('checks/solverfaults.log').read_text().count('REJECT disjoint')==7
bad=p('checks/corruptions.log').read_text().splitlines()
assert len(bad)==40 and all('REJECTED' in s for s in bad[::2])
assert sum('REJECTED' in s for s in bad[1::2])==18
assert '4.37.1' in p('logs/lean.log').read_text()
for q in modes:
    estimates=[c.mp[q,*k] if k[2]==11 else c.vals[q,112,*k] for k in data[q][4]]
    assert max(r[3] for r in estimates)<F('4e-30')
    assert max(r[2] for r in estimates)<F('8.6e-32')
    assert abs(sum(r[0]-r[1] for r in estimates))<F('2.1e-33')
for t in ('4×10-30','8.6×10-32','2.1×10-33'):
    assert t in compact
def table(header,n):
    assert text.count(header)==1
    return text.split(header)[1].strip().splitlines()[:n]
enclosures=table('Q/M N Lp F P Unit Primary Higher order',9)
brackets=table('Field Lower Q/M Upper Q/M Signs',3)
budgets=table('Charge or bracket Pr Ef AN |B| exceeds',6)
mesh=table('k y Cells',6)
assert mesh==['0–6 1.05 1536','7–16 1.07 1536','17–33 1.15 512','34–61 1.22 512','62–83 1.38 512','84–99 1.5 512']
assert 'j<7?' in p('src/tail.cpp').read_text()
scales={}
panelcounts=[]
for q,line in zip(modes,enclosures):
    Q,n,last,top,cnt,unit,I,J=line.split()
    assert q==Q and (int(n),int(last),int(top))==c.cases[q]
    x,r,e,u,pan,skip=data[q]
    assert int(cnt)==len(pan)
    panelcounts.append(int(cnt))
    assert re.fullmatch('10-[0-9]+',unit)
    scale=F(10)**int(unit[2:]);scales[q]=unit
    def interval(t):
        assert t[0]=='[' and t[-1]==']'
        return tuple(F(s)*scale for s in t[1:-1].split(','))
    left,right=interval(I)
    assert left<=x-r-e-u<=x+r+e+u<=right and left*right>0
    y=sum(mid for mid,rad in c.ss[q])
    radius=sum(rad for mid,rad in c.ss[q])+c.other[q]+sum(cost for j,cost in c.newedges[q].values())
    ll,rr=interval(J)
    assert ll<=y-radius<=y+radius<=rr and ll*rr>0 and left*ll>0
    if q in modes[3:]:
        assert ('Scalar ' if q.startswith('0.965') else 'Coupled ')+q+' '+unit in text
        assert q+'/'+unit[3:]+'/'+I[1:-1].replace(',','/')+'/' in p('checks/figures/signs.tex').read_text()
groups=[modes[:1],modes[1:2],modes[2:3],modes[3:5],modes[5:7],modes[7:9]]
assert [sum(len(data[q][4]) for q in G) for G in [modes[:3]]+groups[3:]]==[234,302,174,172]
for line,(lo,hi),label in zip(brackets,groups[3:],['Coupled #2','Coupled #3','Scalar']):
    assert F(hi)-F(lo)==F(9,10**11)
    signs=','.join('+' if data[q][0]>0 else '-' for q in (lo,hi))
    assert line==' '.join([label,lo,hi,signs])
for q0,val,q1 in [(modes[3],'0.9384340482',modes[4]),(modes[5],'0.9878044854',modes[6])]:
    assert F(q0)<F(val)<F(q1) and val in pages[0]
for line,qs,label in zip(budgets,groups,modes[:3]+['Coupled #2','Coupled #3','Scalar']):
    assert line.startswith(label+' ')
    t=re.findall(r'(\d+\.\d+)\s*×\s*10(-\d+)',line)
    assert len(t)==4
    cap=[F(v)*F(10)**int(exp) for v,exp in t]
    for q in qs:
        x,r,e,u,*_=data[q]
        assert all(v<top for v,top in zip((r,e,u),cap)) and abs(x)>cap[3]
for k,shown in [((1,1),'-6.026'),((2,2),'6.024')]:
    rows=[v for key,v in data[modes[5]][4].items() if key[:2]==k]
    assert abs(sum(m for m,r in rows)-F(shown)*F('1e-11'))+sum(r for m,r in rows)<F('5e-15')
    assert shown+'×10-11' in compact
assert '0.59760' in text and '0.597596689' in text and '0.50' in text
for q,n,bound,alt,floor in [('0.50',100,'1.21e-24','2.40e-27',68000),('0.597596689',48,'1.21e-20','1.06e-21',30000)]:
    assert c.tail[q,'256'][0]==n and c.tail[q,'256'][3]<F(bound) and c.other[q]<F(alt)
    row=next(l for l in p('data/seriesC.tsv').read_text().splitlines() if l.startswith(q+'\t'+str(n)+'\t256'))
    x,r=c.pairs(row)[8]
    assert x-r>floor and str(floor) in text
    assert all(v.replace('e','×10') in compact for v in (bound,alt))
assert abs(F('0.597596689')-F('0.59760'))<F('0.000005')
# Bibliographic digits in citation order, including title numerals.
refs="""2000 0012020
01 2026 109 2411.03447
124 171302 2020 1906.11303
104 024066 2021 2105.06521
2026 2609.10755
37 115009 2020 1912.06047
102 085004 2020 2006.10991
127 231301 2021 2103.03714
107 085010 2023 2301.12319
111 044005 2025 2408.13955
111 104061 2025 2501.05549
2024 2411.14964
9 860 1974
9 2707 1974
10 1057 1974
12 1526 1975
1983
2 2024 2404.18959
108 1063 1957
52 4518 1995 9507012
30 165005 2013 1304.3781"""
references=text.split('released as research data.')[-1]
reference_numbers=[v for i,line in enumerate(refs.splitlines(),1) for v in [str(i)]+line.split()]
assert nums(references)==reference_numbers
assert all(v in nums(bib) for v in nums(refs))
assert '0.9650' in text and '0.9671' in text and '0.9675' in text
assert '0.9925' in text
# Classify every occurrence. Keep flattened power pairs as single extraction tokens.
lookup={}
def record(group,tokens):
    for tok in tokens: lookup[tok]=group
record('equation or index',map(str,range(39)))
record('analytic constants','40 45 64 80 81 0.8'.split())
record('mesh and radial parameters','61 62 83 84 99 100 128 150 192 200 256 384 512 1000 1024 1099 1536 0.10 0.25 1.4 1.65 1.78 2.45 2.7'.split()+nums(' '.join(mesh)))
record('publication date',['2026'])
record('flattened powers',['103','1011','210'])
record('literature comparison','3.6 3.9 0.9650 0.9671 0.9675 0.9925 0.1'.split())
record('moment and power identities','59 264 480 491 504 1485 2079 3968 4096 5544 9504 15872 62848 66528'.split())
record('verification counts and parameters','44 64 90 112 125 128 160 172 174 180 192 224 234 256 264 302 338 407 512 544 792 882 883 885 4.37.1 8.6 2.1'.split())
record('low charge and far cutoffs','0.50 0.59760 0.597596689 48 100 1.21 1.06 2.40 30000 68000'.split())
record('mode centers and bracket interiors','0.9384340482 0.9878044854 6.024 6.026'.split())
record('interval or cost', [v for v in nums(' '.join(enclosures+budgets)) if '.' in v or int(v)>38])
srcnums=set(nums(src))
for tok in ('103','210','1011'):
    assert {'103':'10^3','210':'2^{10}','1011':'10^{11}'}[tok] in src
ledger=['page\tline\tcolumn\ttoken\tcomparison']
for page,s in enumerate(pages,1):
    for row,line in enumerate(s.split('\n'),1):
        for m in num.finditer(line):
            v=m.group()
            if page==32 and line in references.splitlines():
                tag='reference'
            elif page>1 and row==1 and m.start()==0:
                tag='page'
            else:
                assert v in lookup,(v,page,line)
                tag=lookup[v]
                if v not in ('103','210','1011') and v not in srcnums:
                    assert v.isdigit() and int(v)<=38 and (v in nums(p('checks/figures/signs.tex').read_text()) or re.search(r'\b[IVX]+\.'+v+r'\b',line) or re.search(r'[\[,\u2013]'+v+r'\b',line)),(v,line)
                if line in enclosures: tag='signed enclosures'
                if line in brackets: tag='oriented brackets'
                if line in budgets: tag='cost inequalities'
                if line in mesh: tag='inverse mesh'
            ledger.append(f'{page}\t{row}\t{m.start()+1}\t{v}\t{tag}')
assert len(ledger)-1==len(nums(text))
result='\n'.join(ledger)+'\n'
if len(sys.argv)>4 and sys.argv[4]=='--ledger':
    sys.stdout.write(result)
else:
    assert result==p('checks/numbers.tsv').read_text()
    print('All',len(ledger)-1,'numeric occurrences matched,',len(set(nums(text))),'distinct tokens')
    print('3 orientations, 18 enclosures, 36 cost inequalities and 21 references verified')
    print('Ledger SHA256',hashlib.sha256(result.encode()).hexdigest())

