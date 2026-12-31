"""Compare pdftotext -raw output to the companion data and an article build.

Run with Python assertions enabled. Numeric tables are position sensitive.
The remaining literal counts are matched as a multiset, including formula
constants, printed metadata and labels. This check does not validate proofs.
"""
import re, sys, hashlib
from collections import Counter
from decimal import Decimal as D, getcontext
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable Python assertions")
getcontext().prec = 80
base = Path(__file__).resolve().parent
src = Path(sys.argv[1])
raw = (src/'raw.txt').read_text()
tex = (src/'manuscript.tex').read_text()
aux = (src/'manuscript.aux').read_text()
bbl = (src/'manuscript.bbl').read_text()
evidence = base/'evidence'
def tokens(t):
    return re.findall(r'[0-9]+(?:\.[0-9]+)*',t)
def match(a,b,label):
    actual,expected=Counter(a),Counter(b)
    assert actual==expected,(label,actual-expected,expected-actual)
    print(label,len(a))
def ball(v):
    x,_,r=v.strip('[]').partition(' +/- ')
    return D(x),D(r or '0')
def read(bits):
    a=[(evidence/h/(str(bits)+'.tsv')).read_bytes() for h in ('arm64','linux-a','linux-b')]
    assert a[0]==a[1]==a[2]
    data={}
    for line in a[0].decode().splitlines():
        p=line.split('\t')
        n={'ROW':3,'LIMIT':1,'CUT':2}[p[0]]
        k=tuple(p[:n])
        assert k not in data
        data[k]=list(map(ball,p[n:]))
    assert sum(map(len,data.values()))==96
    return data
tabs=[read(b) for b in (256,512)]
assert tabs[0].keys()==tabs[1].keys()
diff=[]
for k in tabs[0]:
    for j,((x,r),(y,s)) in enumerate(zip(tabs[0][k],tabs[1][k])):
        assert abs(x-y)<=r+s
        if (x,r)!=(y,s): diff.append((k,j))
assert diff==[(('CUT',c),0) for c in ('2','10','20')]
cs=['2','3','5','10','20']
def enclosure_rows():
    t=raw.split('TABLE I. Enclosures')[1].split('B. Upper endpoints')[0]
    assert re.search(r'c\s+γ = 1/4\s+γ = 1/2\s+γ = 1',t)
    t=re.sub(r'\s*·\s*10(\d+)','e'+r'\1',t)
    return re.findall(r'^(\d+) (\S+) (\S+) (\S+)$',t,re.M)
rows=enclosure_rows()
assert [line[0] for line in rows]==cs
scaled=re.findall(r'^(\d+) (0\.\d{8}) (0\.\d{8})(?=\s|$)',raw,re.M)
assert [line[0] for line in scaled]==cs
for data in tabs:
    for c,*cells in rows:
        L=int(c)**2
        for q,cell in zip('124',cells):
            row=data['ROW',c,q]
            lo=max(x-r for x,r in row[:2])
            hi=sum(row[2])
            if cell=='1':
                assert lo==hi==1 and ((q=='1' and 27*L<=256) or (q=='2' and L<=4))
            else:
                assert cell[0]=='[' and cell[-1]==']'
                a,b=map(D,cell[1:-1].split(','))
                assert a<=lo<=hi<=b and a>0
                assert lo-a<=D(1).scaleb(a.as_tuple().exponent)
                assert b-hi<=D(1).scaleb(b.as_tuple().exponent)
    for c,dual,sine in scaled:
        for printed,(x,r) in zip((dual,sine),(data['ROW',c,'4'][4],data['CUT',c][3])):
            assert D(printed)==(x-r).quantize(D('1e-8'))==(x+r).quantize(D('1e-8'))
    x,r=data['LIMIT',][0]
    front=re.search(r'1/\(8πe\)\s*≃\s*(0\.\d+)',raw)[1]
    assert D(front)==(x-r).quantize(D('1e-20'))==(x+r).quantize(D('1e-20'))
    centre,radius,exponent=re.search(r'x0 = ([0-9.]+),\s*r0 = ([0-9.]+) ×\s*10−(\d+)',raw).groups()
    assert x==D(centre) and r==D(radius).scaleb(-int(exponent))
print('Positive band cells, scaled witnesses, coefficient and ball at both precisions',len(rows)*3,2*len(scaled),front,centre,radius,exponent)
mut=(evidence/'lean/mutations.tsv').read_text().splitlines()
axioms=(evidence/'lean/axioms.log').read_text().splitlines()
assert len(mut)==21 and len(axioms)==60
assert all(l.endswith('REJECTED') for l in mut)
assert all(re.fullmatch(r".+depends on axioms: \[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]",l) for l in axioms)
for module in ['Mesh','Spectral','Price','Sharp']:
    count=len(re.findall(r'^theorem ',(base/(module+'.lean')).read_text(),re.M))
    rejected=sum(l.split('\t')[1]==module for l in mut)
    assert f'{module} {count} {rejected}' in raw
assert f'Total {len(axioms)} {len(mut)}' in raw
assert '4.37.1' in raw and '4.37.1' in (evidence/'lean/version.log').read_text()
assert (evidence/'numerical-mutations.log').read_text().count('exit 2 same TSV False diagnostic FAIL')==18
assert 'all fields 96 checked at both precisions' in (evidence/'independent.log').read_text()
assert ('mp.dps=100' in (base/'cross.py').read_text() and
        'gauss_quadrature(56' in (base/'cross.py').read_text() and
        'ceil(88/d)' in (base/'cross.py').read_text())
for host,version in zip(('arm64','linux-a','linux-b'),('3.6.0','3.0.1','3.0.1')):
    log=(evidence/host/'run.log').read_text()
    assert 'FLINT '+version in raw and log.count('FLINT '+version)==2
assert sum(sum(k[0]=='ROW' for k in data) for data in tabs)*3==90
assert 'arb_rel_accuracy_bits(M.x)>65' in (base/'bounds.cpp').read_text()
assert '55 inputs' in (base/'README.md').read_text()
continuous=re.sub(r'-\n','',raw)
continuous=' '.join(continuous.split())
for expected in ['15 parameter pairs','90 evaluations','100 decimal digits','56-point',
                 't ≥ 88','96 numerical fields','18 numerical mutations',
                 '65 retained relative bits','60 named theorems','21 live',
                 '55 files','256 and 512 bits','SHA-256','4.37.1','3.0.1','3.6.0']:
    assert expected in continuous,expected
assert '7→' not in raw and raw.count('↦')==2
print('Formal, software and verification inventories agree')
# Account for every numeral in the extracted text. Page headings are
# removed only after comparison to the sequence of physical pages.
pages=raw.rstrip('\f\n').split('\f')
for n in range(1,len(pages)):
    head,rest=pages[n].split('\n',1)
    assert head.strip()==str(n+1)
    pages[n]=rest
print('Page headers',len(pages)-1)
body,bib='\n'.join(pages).split('[1] G. Källén,',1)
bib='[1] G. Källén,'+bib
entries=re.split(r'\\bibitem\{([^}]+)\}',bbl)[1:]
cit=dict(re.findall(r'\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
printed=re.split(r'(?m)^\[(\d+)\]\s',bib)[1:]
assert len(printed)==len(entries)==2*len(cit)==102
for i in range(0,len(entries),2):
    key,record=entries[i:i+2]
    assert printed[i]==str(i//2+1)==cit[key]
    expected=tokens(re.sub(r'\\href\{[^}]*\}','',record))
    assert tokens(printed[i+1])==expected,(key,tokens(printed[i+1]),expected)
print('Bibliographic labels and data',len(tokens(bib)))
# Verify all plotted numeric labels against the three separate extracts.
figures=[]
for name in ['strip','amplitude','bounds']:
    text=(src/(name+'.txt')).read_text().strip()
    assert re.sub(r'\s','',text) in re.sub(r'\s','',body)
    figures+=tokens(text)
    if name=='bounds':
        assert ' '.join(cs) in text and '1/(8πe)' in text and '1/(4π2)' in text
        assert re.findall(r'0\.\d+',text)==['0.015','0.020','0.025','0.030']
print('Figure labels',len(figures))
tex=tex.split(r'\begin{document}')[1].split(r'\bibliographystyle')[0]
tex=re.sub(r'\[\d+pt\]', '',tex)
tex=re.sub(r'\\texorpdfstring\{([^{}]*)\}\{[^{}]*\}',r'\1',tex)
labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^{}]*)\}',aux))
eqnums=Counter(re.findall(r'\(([IVXA]+\.\d+)\)',body))
for key in re.findall(r'\\eqref\{([^}]+)\}',tex):
    eqnums[labels[key]]-=1
assert all(n==1 for n in eqnums.values()),[(k,n) for k,n in eqnums.items() if n!=1]
for sec in {k.split('.')[0] for k in eqnums}:
    numbers=sorted(int(k.split('.')[1]) for k in eqnums if k.startswith(sec+'.'))
    assert numbers==list(range(1,1+len(numbers)))
print('Numbered equations',len(eqnums))
# Insert the visible numbers normally supplied by counters or references.
def cite(m):
    ids=sorted(int(cit[k]) for k in m[1].split(','))
    assert ids==list(range(ids[0],ids[-1]+1))
    return ' '+(' '.join(map(str,ids[:1]+ids[-1:])) if len(ids)>1 else str(ids[0]))+' '
tex=re.sub(r'\\cite\{([^}]+)\}',cite,tex)
tex=re.sub(r'\\(?:eq)?ref\{([^}]+)\}',lambda m:' '+labels[m[1]]+' ',tex)
tex=re.sub(r'\\(?:setlength|hspace)\{[^}]*\}(?:\{[^}]*em\})?','',tex)
tex=re.sub(r'\\(?:columnsep|rightskip)\b','',tex)
tex=re.sub(r'\\t?frac(\d)(\d)',r'\1 \2',tex)
tex=re.sub(r'10\^\{?(\d+)\}?',r'10\1',tex)
tex=re.sub(r'\\cdot10',r' 10',tex)

assert tex.count(r'\begin{figure*}')==3
thms=len(re.findall(r'\\begin\{(?:theorem|proposition|lemma|corollary|definition)\}',tex))
assert thms==20
generated=[str(i) for i in range(1,thms+1)]+['1','2','3']+['1','2']
generated.extend(k.split('.')[1] for k in eqnums)
match(tokens(body),tokens(tex)+generated+figures,'Text, formulas, cross-references, tables and figure labels')
assert len(tokens(raw))==len(tokens(body))+len(tokens(bib))+len(pages)-1
print('Extracted tokens checked',len(tokens(raw)),'of',len(tokens(raw)),'unmatched',0)
print('PDF SHA256',hashlib.sha256((src/'manuscript.pdf').read_bytes()).hexdigest())
