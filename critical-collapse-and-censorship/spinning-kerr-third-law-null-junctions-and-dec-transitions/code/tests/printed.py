"""Reconcile printed tokens with the TeX source, structural counters and proof receipts.
Usage from package root: python3 tests/printed.py DIR
DIR contains the settled source tree including .aux, .bbl and pdftotext -raw output named raw.
"""
import re,sys,hashlib
from pathlib import Path
from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Enable assertions")
root=Path(sys.argv[1])
def read(name):return (root/name).read_text()
def log(name):return Path('evidence',name+'.txt').read_text()
def nums(s):return re.findall(r'[0-9]+(?:\.[0-9]+)*',s)
pages=read("raw").rstrip('\f').split('\f')
total=sum(len(nums(p)) for p in pages)
records=[]
for i,p in enumerate(pages,1):
    if i>1:
        assert p.startswith(str(i)+'\n')
        p=p.partition('\n')[2]
    records.append(p)
assert len(pages)==38
pdf='\n'.join(records)
tex=read('manuscript.tex').split(r'\begin{document}')[1].split(r'\bibliographystyle')[0]
aux=read('manuscript.aux')
labels=dict(re.findall(r'\\newlabel\{(.*?)\}\{\{(.*?)\}',aux))
bib=dict(re.findall(r'\\bibcite\{(.*?)\}\{\{(\d+)\}',aux))
assert list(bib.values())==list(map(str,range(1,46)))
roman=['','I','II','III','IV','V','VI','VII','VIII','IX','X','XI','XII','XIII','XIV','XV','XVI','XVII','XVIII']
def expand(s):
    s=re.sub(r'\\label\{.*?\}','',s)
    s=re.sub(r'\\(?:eq)?ref\{(.*?)\}',lambda m:labels[m[1]],s)
    def cite(m):
        ns=[bib[k] for k in m[1].split(',')]
        if len(ns)>2:
            assert list(map(int,ns))==list(range(int(ns[0]),int(ns[-1])+1))
            ns=[ns[0],ns[-1]]
        return ' '.join(ns)
    s=re.sub(r'\\cite\{(.*?)\}',cite,s)
    s=re.sub(r'\\[dt]?frac(\d)(\d)',r'\1 \2',s)
    s=s.replace(r'\dint',' 0 1 ').replace(r'1\,048\,576','1048576')
    # Poppler joins the superscript on the polynomial normalization.
    return s.replace('10^6','106')
sets=[]
def compare(key,a,b,ordered=False):
    x=nums(a)
    y=nums(b)
    if Counter(x)!=Counter(y) or (ordered and x!=y):
        print('MISMATCH',key,'source surplus',Counter(x)-Counter(y),'PDF surplus',Counter(y)-Counter(x))
        if ordered: print(x,y)
        failures.append(key)
    sets.append((key,len(y)))
failures=[]
pdf,sep,refs=pdf.partition('[1] J. M. Bardeen')
assert sep
refs=sep+refs
# Recover ordered numeric content for each individual bibliography entry directly from the .bib file.
entries=dict(re.findall(r'@misc\{(\w+),\n(.*?)\n\}',read('references.bib'),re.S))
items=re.split(r'(?m)^\[(\d+)\] ',refs)
assert len(entries)==45 and len(items)==91
for n,body in zip(items[1::2],items[2::2]):
    key=list(bib)[int(n)-1]
    row=entries[key]
    src=re.sub(r'(?m)^  url = .*','',row)
    compare('reference '+key,bib[key]+' '+src,n+' '+body,True)
    arxiv=re.search(r'arXiv:([a-z0-9/.-]*[0-9])',src)
    if arxiv: assert '/abs/'+arxiv[1]+'}' in row
# Treat floats as separate blocks because page placement can precede their source section.
endings=['turning boundaries.','polynomials\nonly.','separate enclosure.']
for index,f in enumerate(['ergoregion','paths','strips'],1):
    m=re.search(r'\\begin\{figure\}.*?\\end\{figure\}',tex,re.S)
    caption=expand(m[0].split(r'\caption{')[1])
    tex=tex[:m.start()]+tex[m.end():]
    start=pdf.index('(A) EXTERIOR' if index==1 else '(A) COMPARISON')
    end=pdf.index(endings[index-1],start)+len(endings[index-1])
    nodes=' '.join(re.findall(r'\$([^$]*)\$',read(f+'.tex')))
    compare(f,expand(nodes)+' '+str(index)+' '+caption,pdf[start:end],True)
    pdf=pdf[:start]+pdf[end:]
for i,last in enumerate(('0.93035017209','All axiom lists checked individually'),1):
    m=re.search(r'\\begin\{table\}.*?\\end\{table\}',tex,re.S)
    src=expand(m[0])
    src=re.sub(r'\\multicolumn\{\d\}|\\cmidrule\(lr\)\{.*?\}|6pt','',src)
    tex=tex[:m.start()]+tex[m.end():]
    start=pdf.index('TABLE '+roman[i]+'.')
    end=pdf.index(last,pdf.index('512 ',start) if i==1 else start)+len(last)
    compare('table '+roman[i],src,pdf[start:end],True)
    pdf=pdf[:start]+pdf[end:]
# Regenerate equation counters from displays and numbered lines, independently of the PDF.
sec=re.split(r'\\section\{',tex)
out=re.split(r'(?m)^[IVX]+\. [A-Z]',pdf)
assert len(sec)==len(out)==len(roman)
no=iter(range(1,16))
for i,(s,p) in enumerate(zip(sec,out)):
    s=re.sub(r'\\begin\{(?:lemma|remark|proposition|corollary)\}',lambda m:' '+str(next(no))+' ',s)
    # Each align row generates a number unless explicitly suppressed.
    count=s.count(r'\begin{equation}')
    for block in re.findall(r'\\begin\{align\}(.*?)\\end\{align\}',s,re.S):
        count+=len(block.split('\\\\'))-block.count(r'\nonumber')
    for num in range(1,count+1):
        assert '('+roman[i]+'.'+str(num)+')' in p
    # TeX emits raised indices and upper integration limits first.
    eqns=re.findall(r'\(([IVX]+\.\d+)\)',p)
    source_tags=[labels[k] for k in re.findall(r'\\eqref\{(.*?)\}',s)]
    assert Counter(eqns)==Counter(source_tags+[roman[i]+'.'+str(k) for k in range(1,count+1)])
    body=re.sub(r'\([IVX]+\.\d+\)','',p)
    ordered_tex=re.sub(r'\\eqref\{.*?\}','',s)
    ordered_tex=ordered_tex.replace(r'\dint',r'\int_0^1')
    ordered_tex=re.sub(r'_(\{[a-z,]*\d+\}|\d)\^(\{\-\d+\}|\d)',r'^{\2}_{\1}',ordered_tex)
    ordered_tex=ordered_tex.replace(r'_{\ell=0}^{i-1}',r'^{i-1}_{\ell=0}')
    compare('ordered '+roman[i],expand(ordered_tex),body,True)
    sets.pop()
    s=expand(s)+' '+' '.join(str(n) for n in range(1,count+1))
    compare('section '+(roman[i] or 'front matter'),s,p)
print('printed total',total,'accounted for',len(pages)-1+sum(v for k,v in sets))
assert not failures,failures
assert total==len(pages)-1+sum(v for k,v in sets)
for k,v in sets:print(k,v,'PASS')

# Independent rational reconstructions of the point and the constants.
r,y,P,A,c=F(47,32),F(1,2),F(1,4),F(13,16),2
S=r*r+y*y
R=r*r-2*r+A
H=A-y*y
delta=(c*c-1)*P**2
U2=P*P-R
V2=H-P*P
assert (A+delta)*c**2==4 and (r-1)**2>1-A and r>1 and c*r>2
assert r-1==F(15,32) and 3*(r-1)**2>y*y and (r-1)**2<F(1,4)
assert U2==F(31,1024) and V2==F(1,2)
assert (c*r,c*y)==(F(47,16),1)
fr,fy=2*(y*y-r*r)/S**2,-4*r*y/S**2
dif=(1-c*c)*((R-P*P)*fr**2+(H-P*P)*fy**2)/(c*c*S)
assert dif==-F(3271279393112064,91009057767790625)
for label,val in [('R',R),('D',H),('F',(H-R)/S),('u^2',U2),('v^2',V2),
                  ('R2',4*(R+delta)),('D2',4*(H+delta)),('gradF2-gradF1',dif)]:
    assert label+' '+str(val)+'\n' in log('junction')
f=(1-F(1,4))/2
assert f*(r-1)*32/31==F(45,248) and f*y==F(3,16)
assert F(45,248)**2*31>F(3,16)**2*2
assert 'trace jump = -3*sqrt(2)/16 + 45*sqrt(31)/248' in log('stress')
assert 'conservation' in log('stress-general')
assert 'CKY 64 components PASS' in log('kerr') and 'signed complex phase PASS' in log('kerr')
assert 'PASS ingoing Kerr' in log('constraints')
print('PASS shell invariants, orientation, curvature and endpoint witnesses')
length=F(1,100)+F(1,2)-F(1,61*62)
assert length==F(96391,189100) and str(length) in log('profile')
assert F(10001,10000)-2*F(1,2)==F(1,10000)
assert F(15,8)*(1-F(2,3)+F(1,5))==1 and F(9,7)*(1-1+F(7,9))==1
assert 21*22==462 and 11*12==132 and 8*7*2==112 and 60*2==120
assert 6*(F(1,2)-F(1,3))==30*(F(1,3)-F(1,2)+F(1,5))==1
alpha=[-509077,-248330,160814,-52891,10457]
assert alpha[0]+sum(max(n,0) for n in alpha[1:])<0
for n in alpha: assert str(abs(n)) in read('manuscript.tex') and str(abs(n)) in Path('src/cert.cpp').read_text()
assert 'PASS alpha derivative' in log('profile')
assert 512*2048==1048576
# sqrt(2) < 191/135 gives an exact bound on 1/(5C) for comparison data.
assert F(191,135)**2>2 and 1/(5*F(9,7)*(F(191,135)-1))>=F(375,1000)
assert D('.1696233')+D('.375')>D('.544')
assert 12*F('.015')*F('8.76')>F('.76')*2*F('1.01')**3
print('PASS affine length, primitive constants, profile coefficients, mass and determinant estimates')
table=re.findall(r'(?m)^(256|512) ((?:\d+\.\d+ ){4}\d+\.\d+)$',read('raw'))
assert len(table)==2
arb=log('arb')
vals=re.findall(r'_lower=\[([^ ]+) \+/- (.*?)\]',arb)
assert len(vals)==10 and vals[5]==('0.01579512304080606','3.15e-18')
for j,(prec,row) in enumerate(table):
    assert f'FLINT 3.6.0 bits={prec} u_cells=512 t_cells=2048 workers=4' in arb
    for i,(v,g,h) in enumerate(zip(row.split(),('0.01579512','8.76','0.169','0.723','0.930'),
                                  ('0.015','8.76','0.1696233','0.7235705','0.93035017'))):
        mid,err=vals[5*j+i]
        assert D(mid)-D(err)>D(v)>max(D(g),D(h))
        assert g in pdf and h in pdf
assert 'version 4.37.1' in log('lean')
for ns,count in [('Junction',40),('Flux',34),('Patch',16)]:
    assert len(set(re.findall("^'("+ns+r"\.\w+)' depends on axioms",log('lean'),re.M)))==count
assert 40+34+16==log('lean').count('depends on axioms')==90
assert log('controls').count('REJECT ')==24
assert log('python-controls').count('exit 1')==18+2+3+12
print('PASS table against midpoint minus radius, weaker printed thresholds, versions and check counts')
for name in ['manuscript.pdf','manuscript.tex','manuscript.bbl','references.bib','ergoregion.tex','paths.tex','strips.tex','raw']:
    print(hashlib.sha256((root/name).read_bytes()).hexdigest(),name)
for i,page in enumerate(pages,1):
    print('page',i,'tokens',len(nums(page)),' '.join(nums(page)))
print('PASS',total,'of',total,'printed numeric tokens')

