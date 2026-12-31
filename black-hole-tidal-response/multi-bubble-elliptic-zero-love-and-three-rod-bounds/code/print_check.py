"""Verify the printed numerical data using the compiled source and certified transcripts."""
from pathlib import Path
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
import re,sys
inputs=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()
from collections import Counter
if not __debug__: raise SystemExit("Use ordinary Python.")
getcontext().prec=75
def read(n): return (inputs/n).read_text(encoding="utf-8")
def digits(s): return ''.join(re.findall('[0-9]',s))
def tokens(s): return re.findall(r'[0-9]+(?:\.[0-9]+)*',s)
raw=read("raw.txt")
plain=read("extract.txt")
tex=read("manuscript.tex").split(r"\begin{document}",1)[1]
aux=read("manuscript.aux")
bib=read("references.bib")
pages=raw.rstrip('\f').split('\f')
regular=plain.rstrip('\f').split('\f')
assert len(pages)==len(regular)==32
for i,(l,r) in enumerate(zip(pages,regular),1):
    assert Counter(digits(l))==Counter(digits(r))
    if i>1: assert l.splitlines()[0]==str(i)
body,refs=re.split(r'(?=\[1\] M\. Bianchi)',re.sub(r'\f\d+\n','\n',raw))
labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
citations=dict(re.findall(r'\\bibcite\{([^}]+)\}\{\{([0-9]+)\}',aux))
ids=dict(re.findall(r'@misc\{(\w+),.*?eprint = \{([^}]*)\}',bib,re.S))
assert len(citations)==len(ids)==34
records="""hep-th/0110258 hep-th/0408141 2011.08851 2012.13407 2106.05118 2107.13551 2212.07504 2305.15105 2402.06621 2105.04245 2109.09804 2007.01743 2008.01445 1905.05194 2005.11323 2006.10750 2007.09152 hep-th/0005049 hep-th/0206072 hep-th/0505166 2102.08917 2103.01234 2209.02091 2303.16036 2010.00593 2105.01069 1503.03240 2410.08128 2410.10952 2605.03018 2611.39975 2612.12072 2612.33430 1611.02831""".split()
assert sorted(ids.values())==sorted(records)
for k in ids:
    assert 'https://arxiv.org/abs/'+ids[k] in bib
ordered=[ids[k] for k in sorted(citations,key=lambda k:int(citations[k]))]
assert re.findall(r'arXiv:([a-z0-9./-]+)',refs)==ordered
for i,entry in enumerate(re.split(r'\[\d+\]',refs)[1:]):
    code=ordered[i].split('/')[-1]
    year="20"+code[:2]
    extra={'2212.07504':'2','2303.16036':'5'}.get(code,'')
    assert digits(entry)==extra+digits(code)+year
assert re.findall(r'\[(\d+)\]',refs)==list(map(str,range(1,35)))
cseq=[]
for keys in re.findall(r'\\cite\{([^}]+)\}',tex):
    nums=[int(citations[k]) for k in keys.split(',')]
    if len(nums)>2:
        assert nums==list(range(nums[0],nums[-1]+1))
        nums=[nums[0],nums[-1]]
    cseq+=nums
cpattern=r'\[([0-9]+(?:,\s*[0-9]+|–[0-9]+)*)\]'
printed=[int(t) for seg in re.findall(cpattern,body) for t in tokens(seg)]
assert printed==cseq,(printed,cseq)
body=re.sub(cpattern,'',body)
# Count the equation rows and all cross-references independently.
secnums='I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI'.split()
sections=tex.split(r'\section{')[1:]
assert len(sections)==len(secnums)
eqtags=[]
for name,part in zip(secnums,sections):
    n=0
    for env,lines in re.findall(r'\\begin\{(equation|align)\}(.*?)\\end\{\1\}',part,re.S):
        lines=re.sub(r'\\begin\{cases\}.*?\\end\{cases\}','',lines,flags=re.S)
        n+=sum(r'\nonumber' not in row for row in lines.split(r'\\'))
    eqtags.extend(name+'.'+str(i) for i in range(1,n+1))
eqrefs=[labels[k] for k in re.findall(r'\\eqref\{([^}]+)\}',tex)]
tag=r'\(([IVX]+\.\d+)\)'
assert Counter(re.findall(tag,body))==Counter(eqtags+eqrefs)
body=re.sub(tag,'',body).replace("The-\norem","Theorem")
def stripstruct(s):
    s=re.sub(r'\\(?:label|cite|eqref|ref|href)\{[^}]*\}','',s)
    return s.replace(r'\half','12')
expected=[labels[k] for k in re.findall(r'\\ref\{([^}]+)\}',tex)]
expected=[e for e in expected if digits(e)]
extra=re.findall(r'(?:Lemma|Theorem|Fig\.|Figure|Definition)\s+([IVX.]*\d+)',body)
assert Counter(extra)==Counter(expected+['1','2','3','IV.1','VI.1','IX.1']),(extra,expected)
body=re.sub(r'(?:Lemma|Theorem|Fig\.|Figure|Definition)\s+[IVX.]*\d+','',body)
figs=re.findall(r'\\begin\{figure\*\}(.*?)\\end\{figure\*\}',tex,re.S)
tabs=re.findall(r'\\begin\{table\*?\}(.*?)\\end\{table\*?\}',tex,re.S)
for j,(start,end) in enumerate([('Weyl half-plane','specified path.'),('Outer chart','both directions.'),('Axis and choice','binding.')]):
    chunk=re.search(re.escape(start)+'.*?'+re.escape(end),body,re.S)[0]
    art,caption=chunk.split('FIG. '+str(j+1)+'.',1)
    assert digits(caption)==digits(stripstruct(figs[j]))
    assert tokens(art)==[['1'],['0','0','1','2','1','1','2','3','4','2','1','87','87','87','115','3','4'],['1','2','2','17','81','4','1','0','1','1','2','1']][j],tokens(art)
    body=body.replace(chunk,'')
for j,(start,end) in enumerate([('TABLE I.','ABA 2 6 Eq.'),('TABLE II.','0.00454790059320'),('TABLE III.','109.142')]):
    chunk=re.search(re.escape(start)+'.*?'+re.escape(end),body,re.S)[0]
    assert digits(chunk)==digits(stripstruct(tabs[j])),(chunk,digits(stripstruct(tabs[j])))
    body=body.replace(chunk,'')
source=stripstruct(re.sub(r'\\begin\{((?:table|figure)\*?)\}.*?\\end\{\1\}','',tex,flags=re.S))
# TeX emits a superscript before a paired subscript in the PDF content stream.
source=re.sub(r'\\hspace\{\d+pt\}','',source)
source=re.sub(r'(_(?:\d|\{\d+\}))(\^(?:\d|\{-[0-9]/[0-9]\}))',r'\2\1',source)
assert digits(source)==digits(body)
print("Source, numerical sequence in body",len(digits(body)),"digits in order")
print("Checked",len(eqtags),"equations,",len(eqrefs),"equation references,",len(ids),"references and years")
print("Checked three figure streams, three tables, pagination, theorem and citation numbers")
# Scientific values are checked separately from typography and equation numbering.
root=Path(__file__).resolve().parent
def data(n): return read(root/n)
def log(name): return data("logs/"+name+".log")
def balls(line):
    return [(D(m)-D(r),D(m)+D(r)) for m,r in re.findall(r'\[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',line)]
def rounded(pair,s,exp=0):
    unit=D(10)**(exp-len(s.partition('.')[2]))
    v=D(s)*D(10)**exp
    assert v-unit/2 < pair[0] <= pair[1] < v+unit/2,(s,pair)
seen=Counter()
def include(*ts): seen.update(ts)
include('5.3','5.62','5.4','5.21','2.21','2.22','4.14','4.15','4.37.1','0.9.0')
assert len(log('Certificate').splitlines())==90 and 'Lean (version 4.37.1,' in log('Certificate')
assert log('Certificate').count('depends on axioms:')==89
assert log('Certificate').count('axioms: [propext]')==1
assert len(data('changes.tsv').splitlines())==44
assert log('Live').count('LIVE ')==len(data('live.tsv').splitlines())==13
assert 44+13==57
assert log("validation").strip().endswith("PASS")
assert log("domain").count("0.9.0 bits")==2
assert log("domain").count("PASS 28473 boxes, 40 full rectangle covers")==2
for n in (87,115):
    assert log("domain").count('moments checked '+str(2*n))==2
for n in (40,64,88):
    assert log("cross").count('order %d nodes %d '%(n,4*n*n))==2
for j in (0,1):
    trial=[tuple(map(int,l.split())) for l in data('trial%d_5.dat'%j).splitlines()]
    assert len(trial)==34 and all(abs(c)<8*10**17 for i,u,k,c in trial)
    assert {row[:3] for row in trial}=={(i,u,k) for i in range(1,6) for u in range(5) for k in range(4) if i+u+k<=5}
assert 18*87**2+2*115**2==162692
assert 4*5*4*3==240 and 2*sum([1,2,3,7,23])==72
for rho,n in [(Q(5,2),87),(Q(2),115)]:
    error=lambda m:16*2**180*rho**(-2*m)/(1-1/rho)
    assert error(n)<Q(1,2**43)<=error(n-1)
assert Q(15,8*2**43)<Q(2132,10**16)
include('2.132')
assert "2.132 ·10−13" in raw
# Table II. Recheck both the direct diagnostic and every certified lower and upper ball.
rows=re.findall(r'^(ABC|ABA) (0\.\d+) (\d\.\d+) ·10−(\d+) (0\.\d+) (0\.\d+)',raw,re.M)
bounds=re.findall(r'(0\.\d+) < K22 < (0\.\d+)',raw)
assert len(rows)==len(bounds)==2
for m,((pattern,fp,cap,exp,left,right),(lo,hi)) in enumerate(zip(rows,bounds)):
    assert pattern==['ABC','ABA'][m]
    include(fp,cap,left,right,lo,hi,lo,hi)
    assert D(lo)<D(left)<D(right)<D(hi)
    assert str(int(D(lo)*10**11))+","+str(int(D(hi)*10**11)) in data('breaker.py')
    for s in [lo,hi]: assert tokens(raw).count(s)==2 and len(s.split('.')[1])==11
    direct=re.findall(r'^'+str(m)+r' FP .+$',log("cross"),re.M)
    assert len(direct)==6
    for line in direct:
        b,w,_=balls(line)
        rounded(b,fp)
        rounded(w,cap,-int(exp))
    count=0
    for host in ['arm','linuxA','linuxB']:
        label=['distinct','alternating'][m]
        panels=log('breaker-'+host)
        assert panels.count("nodes 162692\n")==2
        assert panels.count('order 87\n')==36 and panels.count('order 115\n')==4
        for line in re.findall('^'+label+' K .+$',panels,re.M):
            low,width,high=balls(line)
            assert D(left)<=low[0]<high[1]<=D(right)
            assert 0<width[0]<high[1]-low[0]
            count+=1
    assert count==6
print('Continuum brackets, finite parts, energy caps and analytic error passed')
# Table III and binding ratios, with signs retained.
pair=re.findall(r'^(1\.\d+) (\d+\.\d+) (\d+\.\d+) −(\d+\.\d+)(?: ·10(\d+))?$',raw,re.M)
binding=re.findall(r'0\.999\d+',raw)
assert len(pair)==4 and len(binding)==2
include(*binding)
for j,(t,d,g,cm,power) in enumerate(pair):
    include(t,d,g,cm)
    for host in ['arm','linuxA','linuxB']:
        history=log('arb-'+host)
        assert re.findall('^bits (.*)$',history,re.M)==['256','512']
        assert history.count('jets 240\n')==history.count('finite tide period tests 72\n')==2
        lines=re.findall(r'^t '+str(Q(t))+r' d/M.*$',history,re.M)
        assert len(lines)==2
        for line in lines:
            dist,lead,factor,mid,center,ratio,test=balls(line)
            assert lead[0]>0>mid[1] and center[1]<0
            rounded(dist,d)
            rounded(factor,g)
            rounded(center,'-'+cm,int(power or 0))
            if j<2: rounded(test,binding[j])
mass=Q(1,18)
factor=4*mass*(1-mass)
mid=-Q(13,27)**4/16
assert factor==Q(17,81) and mid==-Q(28561,8503056)
assert factor*mid==-Q(485537,688747536)
assert '17/81 -28561/8503056 -485537/688747536' in log('exact')
assert '64/2187 61/16 9/8 9/2 61/18 71/9' in log('algebra')
assert Q(61,16)/Q(9,8)+Q(9,2)==Q(71,9)
assert -Q(64,2187)*4*Q(9,4)/Q(2,9)==-Q(32,27)
for s in ('17/81','28561','8503056','485537','688747536','64/2187','61/16','9/8','9/2','61/18','71/9'):
    assert s in raw
assert Counter(t for t in tokens(body) if '.' in t)+Counter(t for tab in tabs for t in tokens(stripstruct(tab)) if '.' in t)==seen
assert Counter(t for t in tokens(plain) if '.' in t)==seen+Counter(k for k in ordered if '.' in k)
print("Model rows, centering fractions, family arithmetic, binding ratios and all decimal tokens passed")
ledger=data('numeric.tsv').splitlines()
assert ledger[0]=="extraction\tpage\tposition\ttoken"
for mode,sheets in (("raw",pages),("reading",regular)):
    expected=[l for l in ledger[1:] if l.startswith(mode+"\t")]
    generated=[f"{mode}\t{p}\t{i}\t{t}" for p,sheet in enumerate(sheets,1)
               for i,t in enumerate(tokens(sheet),1)]
    assert generated==expected,mode
    print(mode,"numeric tokens",len(generated),"of",len(expected))
assert len(ledger)==1+len(tokens(raw))+len(tokens(plain))
print("Digits in each extraction",len(digits(raw)))
print("PASS")
