"""Reconcile pdftotext -raw numbers against sources and exact evidence.
Use the publication PDF and an isolated build of the source archive.
See README.md for extraction commands. Python 3.12, assertions enabled.
"""
from pathlib import Path
from collections import Counter
import re,sys,json,ast
from fractions import Fraction as Q
from decimal import Decimal
from verify import det,rank
if sys.flags.optimize:raise ValueError("assertions required")
inp=Path(sys.argv[1])
def read(f):return (inp/f).read_text()
def log(f):return (Path("logs")/f).read_text()
def nums(s):return re.findall(r'\d+(?:\.\d+)*',s)
def need(x,s):
    assert x in s,x
def compact(s):return re.sub(r'\s','',s).replace('−','-')
raw=read("raw.txt")
tex=read("manuscript.tex")
bbl=read("manuscript.bbl")
T=compact(raw)
pages=raw.rstrip('\f\n').split('\f')
assert len(pages)==34
for k,p in enumerate(pages[1:],2):
    assert p.splitlines()[0]==str(k)
total=len(nums(raw))
text='\n'.join([pages[0]]+[p.split('\n',1)[1] for p in pages[1:]])
# Cross-check all numbered items before removing the structural tokens.
roman='I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI'.split()
body,bib=text.split('[1] D. Lovelock,',1)
items=re.split(r'\\bibitem\{[^}]+\}',bbl)[1:]
assert len(items)==28
refs=re.split(r'(?m)^\[(\d+)\] ','[1] D. Lovelock,'+bib)
for i,it in enumerate(items,1):
    assert refs[2*i-1]==str(i)
    rendered=re.sub(r'\\href\{[^}]+\}', '',it)
    assert nums(rendered)==nums(refs[2*i]),(i,nums(rendered),nums(refs[2*i]))
labels=re.findall(r'\(([IVX]+)\.(\d+)\)',body)
parts=re.split(r'(?m)^([IVX]+)\. (?=[A-Z])',body)
assert parts[1::2]==roman
sources=re.split(r'\\section\{',tex.split(r'\begin{document}')[1])
assert len(sources)==17
for r,src in zip(roman,sources[1:]):
    expected=0
    for kind,eq in re.findall(r'\\begin\{(align|equation)\}(.*?)\\end\{\1\}',src,re.S):
        eq=re.sub(r'\\bsm.*?\\esm','',eq,flags=re.S)
        expected+=1+(eq.count(r'\\')-eq.count(r'\notag') if kind=='align' else 0)
    assert {int(j) for h,j in labels if h==r}==set(range(1,expected+1)),(r,expected)
eqpat=r'\([IVX]+\.\d+\)'
citepat=r'\[\d+(?:(?:, *|–)\d+)*\]'
thpat=r'(?:Lemma|Theorem|Proposition|Corollary|Figure|FIG\.|Fig\.)\s*\d+'
citations=[int(n) for v in re.findall(citepat,body) for n in nums(v)]
assert set(citations)==set(range(1,len(items)+1))
seen=re.findall(thpat,body)
for x in seen:
    n=int(nums(x)[0])
    assert 1<=n<=(3 if x.lower().startswith('fig') else 9)
for i,name in enumerate(('Lemma','Proposition','Lemma','Theorem','Proposition','Corollary','Proposition','Lemma','Lemma'),1):
    need(name+' '+str(i),body)
# Each remaining token is matched to its own section, including repeated
# powers, indices, chart parameters, axis labels and printed constants.
figs=['taub','dispersion','ranks']
sections=parts[0::2]
scientific=0
diffs=[]
for i,(txt,src) in enumerate(zip(sections,sources)):
    for pat in [eqpat,citepat,thpat]:txt=re.sub(pat,' ',txt)
    src=re.sub(r'\\(?:cite|label|ref|eqref)\{[^}]+\}', ' ',src)
    src=re.sub(r'\\includegraphics\[[^]]+\]\{figures/(\w+)\.pdf\}',lambda m:' '+read(m[1]+'.txt')+' ',src)
    src=re.sub(r'\\(?:t?frac)(\d)(\d)',r'\1 \2',src)
    src=re.sub(r'\\id\b',' 1 ',src)
    src=re.sub(r'\d+(?:\.\d+)?(?:pt|em|mm|\\linewidth)\b',' ',src)
    src=re.sub(r'\\linespread\{[^}]+\}', '',src)
    # Superscripts of ten are adjacent to the base in the extracted text.
    src=re.sub(r'10\^\{(\d+)\}',r'10\1',src)
    src=re.sub(r'10\^(\d)',r'10\1',src)
    found,expected=Counter(nums(txt)),Counter(nums(src))
    if found!=expected:diffs.append((i,dict(found-expected),dict(expected-found)))
    scientific+=sum(found.values())
print('section deltas (index, extra, missing)',diffs)
print('pages',len(pages),'equations',len(set(labels)),'bibliography',len(items))
print('tokens',total,'source and figure literals',scientific,'structural and bibliographic',total-scientific)
assert not diffs

# Independent numerical checks of all four tables and the main results.
rb=log('rebuild.txt')
for key in ('frame','contacts','plane','sensitivity'):
    need('PASS\nEND '+key,rb)
def lines_after(tag,n):
    return text.split(tag+'\n',1)[1].splitlines()[:n]
rows=lines_after("m n r E3 O3",4)
for ln in rows:
    m,n,r,e,o=map(Q,ln.replace('−','-').split())
    rho=n*n+r*r
    assert e==9*n*(r*r-n*n)/rho**3
    assert o==-9*(r**4-6*n*n*r*r+n**4)/(4*r*rho**3)
    need(f'sample {m} {n} {r} [0, {e}] [0, {o}]',log('taub.txt'))
    need(f'cubic r,n {r} {n} {e} {o}',rb)
need('-94,216125.(I.2)',T)
need('(0,0),(6,-24),(0,36)',T)
need('-24,-144',T)
need('-3/2,-9/2',T)
need('Matrix([[0, 6, 0], [0, -24, 36]])',rb)
need('Matrix([[-24, 0, 0], [0, -144, 0]])',rb)
need('Matrix([[-3/2, 0, 0], [0, -9/2, 0]])',rb)
need('Matrix([[128*a, 64*b], [64*b, 128*c]])',rb)
need('Y=128y0',T)
need('64y0a2',T)
need('4a1a3-a22=0',T.replace('a2\n','a2'))
need('a(1,±2i,-1)',T)
need('µ=128c4λ',T)
need('2E=c(1+i)-µk3',T)
need('µk3+2k=2√2q+c(1+i)',T)
need('exact Gaussian residual',log('plane.txt'))
need('21×15matrixofrank14',T)
need('jet contraction (21, 15) rank 14',log('chiral.txt'))
need('-1152-336i625',T)
need('-1152/625 - 336*I/625',log('chiral.txt'))
data=json.loads(log('contact.json'))
assert len(data)==25
w0=None
agg={}
for ln,(key,rec) in zip(lines_after("w a b d r l",len(data)),data.items()):
    w,a,b,N=ast.literal_eval(key)
    vals=[w,a,b,*rec['ranks'][:3]]
    assert list(map(int,ln.split()))==vals[int(w==w0):]
    assert sum(rec['euler'])==rec['ranks'][0] and w==2*(a+b)+N
    need(key+' Euler '+str(rec['euler'])+' independent ranks '+' '.join(map(str,rec['ranks'])),rb)
    counts=agg.setdefault(w,[0]*4)
    for j,x in enumerate(rec['ranks']):counts[j]+=x*(1+(a!=b))
    w0=w
for key in [(12,2,2,4),(10,4,0,2)]:
    need(','.join(map(str,data[str(key)]['euler'])),T)
need('w' + ''.join(map(str,agg)) + ''.join(label+''.join(str(r[j]) for r in agg.values()) for j,label in enumerate(['dim','pp','plane'])),T)
ratios=','.join(f'{r[1]}/{r[0]}' for r in agg.values())
need(ratios,T)
need(ratios.replace(',8/','and8/'),T)
for w,r in agg.items():
    need(f'{w} {r[1]}/{r[0]}',read('ranks.txt'))
need(','.join(str(r[3]) for r in agg.values())+',exhausting'+str(sum(r[3] for r in agg.values())),T)
# Frequency ranks, exact exceptional combinations and the projected minor.
names=['Taub alone','bare','eight','twelve','allSS',None,'arbitrary algebraic quadratic S + four linear, inclinations']
lines=lines_after('Test Alone With rotation',7)
for nm,ln in zip(names,lines):
    if nm is None:
        need('(91, 19) rank 17 projection 0',rb)
        expected=['0']
    else:
        expected=re.findall('^'+re.escape(nm)+r'(?: \+ rotating)? shape .*?projected nullity (\d+)',log('taub.txt'),re.M)
    assert nums(ln)==expected,(ln,expected)
mat=json.loads(log('matrices.json'))
assert len(mat['tilt'])==24 and len(mat['quotient'])==72
need('p∈{0,1/3,-1/3,2/3,-2/3}',T)
for j in range(-4,5):
    f=1/(1+Q(j,5)**2)
    for p in (0,Q(1,3),Q(-1,3),Q(2,3),Q(-2,3)):assert f*p*p-1/f<0
need('45timelikeconormals',T)
need('90rowsandrotationhaverank17in19',T.replace('-',''))
need('72complex',T)
M=[[Q(x) for x in row] for row in mat['twelve']]
for idx,(v,r) in enumerate([([1,0,0,-1,Q(1,48),0,Q(-1,48)],{1:4,7:Q(-1,12),12:Q(5,21)}),
                           ([0,1,1,0,0,Q(1,24),0],{2:4,8:Q(-1,12),11:Q(-5,21)})],1):
    need(f'v{idx}=('+','.join(map(str,v))+')',T)
    need(','.join(f'r{j}={c}' for j,c in r.items()),T)
    x=v+[r.get(j,0) for j in range(1,13)]
    assert v[4]+v[6]==0 and all(sum(a*b for a,b in zip(row,x))==0 for row in M)
M=json.loads(log('selected.json'))
d=det(M)
assert d==int(log('minor.txt').split()[0])>0 and rank(M[:-1])==10
need('∆='+str(d)+'.',T)
dec,exp=format(Decimal(d),'.17e').split('e')
need('∆≃'+dec+'×10'+str(int(exp)),T)
piv=ast.literal_eval(log('selected.txt').split('real rows ')[1].split(' minor')[0])
need(','.join(map(str,piv))+'.(XIII.17)',T)
assert M[piv.index(32)]==[0,-3,1,0,0,288,0,0,0,42,0]
need('-3c2+c3+288c6+42r11=0',T)
need('c5+c7=0',T)
# Counts and precision claims are bound to records, separately from
# source matching of symbols, small integers and structural numbers.
proof=log('lean.txt')
for f in Path("lean").glob('*.lean'):
    n=len(re.findall(r'^theorem ',f.read_text(),re.M))
    need(f.stem+' '+str(n)+' ',raw)
assert proof.count('depends on axioms:')==78 and proof.count('does not depend on any axioms')==5
assert proof.count('REJECTED ')==13 and rb.count('identical ')==13
need('83/83',T)
need('4.37.1',T)
assert T.count('13/13')==2
need('57/57',T)
assert len(log('input-record.txt').splitlines())==57
arb=[log('arb-'+h+'.txt') for h in 'ABC']
for a in arb:
    assert a.count('PASS\n')==2 and a.count('343 triples')==2
    assert a.count("mu=")==16
    for bit,acc in [(256,247),(512,503)]:
        need('precision '+str(bit)+' bits',a)
        need('min relative bits (capped) '+str(acc),a)
        need(str(acc),T)
assert sum(a.count('contact minors checked: 50')*50 for a in arb)==300
faults=log('faults.txt').splitlines()
for bits in ('256','512'):
    rejects=[x for x in faults if x.startswith(bits+' ') and ' REJECT ' in x]
    assert len(rejects)==63 and sum('duplicate label' in x or 'trailing ' in x for x in rejects)==3
for x in ('6/6','300','343','120/120','256and512','82','140'):need(x,T)
assert rb.count('82 printed fields checked at 140 decimal digits')==3
print('Tables I-IV, signed samples, restrictions, completions, determinant, formal and interval records PASS')
print(f'PASS {total}/{total} extracted numeric tokens, zero unexplained')

