"""Compare every extracted numeric occurrence with the source, counters and figure text."""
from pathlib import Path
import collections, csv, io, hashlib, subprocess, re, sys, tempfile
if not __debug__: raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parents[1]
a=root/'article'
def read(p): return (root/p).read_text()
def extract(path):
    assert len(subprocess.check_output(['pdfimages','-list',path]).splitlines())==2
    return subprocess.check_output(['pdftotext','-raw',path,'-']).decode()
rx=r'[0-9]+(?:\.[0-9]+)*'
def nums(t):return re.findall(rx,t)
def counts(t):return collections.Counter(nums(t))
raw=extract(root/'manuscript.pdf')
pages=raw.rstrip('\n\f').split('\f')
s=read(a/'manuscript.tex').split(r'\begin{document}')[1]
s=re.sub(r'\\input\{(\w+)\}',lambda m:read(a/(m[1]+'.tex')),s)
table_names=re.findall(r'\\tabledata\{(\w+)\}',s)
assert table_names==['quadrupole','third','mixed','octupole']
with tempfile.TemporaryDirectory(dir=root) as td:
    subprocess.run([sys.executable,'-B',root/'checks/tables.py',td],check=True)
    for name in table_names:
        assert (Path(td)/(name+'.tex')).read_bytes()==(a/(name+'.tex')).read_bytes()
s=re.sub(r'\\tabledata\{(\w+)\}',lambda m:read(a/(m[1]+'.tex')),s)
figs={n:extract(root/n) for n in re.findall(r'\\includegraphics\[.+?\]\{([^}]+)\}',s)}
assert len(figs)==3
s=re.sub(r'\\includegraphics\[.+?\]\{([^}]+)\}',lambda m:figs[m[1]],s)
s=re.sub(r'\\label\{[^}]*\}|\\(?:begin|end)\{[^}]*\}','',s)
bib=re.sub(r'\\href\{[^}]+\}|\\begin\{thebibliography\}\{99\}','',read(a/'manuscript.bbl'))
s+='\n'+bib
aux=read(a/'labels.txt')
labs=dict(re.findall(r'^\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux,re.M))
cites=dict(re.findall(r'^\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux,re.M))
s=re.sub(r'\\(?:eqref|ref)\{([^}]+)\}',lambda m:labs[m[1]],s)
def citation(m):
    ids=[int(cites[x]) for x in m[1].split(',')]
    if len(ids)>2 and ids==list(range(ids[0],ids[-1]+1)): ids=[ids[0],ids[-1]]
    return ' '.join(map(str,ids))
s=re.sub(r'\\(?:cite|bibitem)\{([^}]+)\}',citation,s)
s=re.sub(r'\\num\{([^}]+)\}\{([^}]+)\}',r'\1 x 10 ^ \2',s)
s=re.sub(r'\\[td]?frac(\d)(\d)',r'\1 / \2',s.replace(r'\half',r'\tfrac12'))
sections=dict(zip('I II III IV V VI VII VIII IX X XI A B'.split(),[4,4,9,15,7,8,7,6,6,5,0,8,7],strict=True))
eq={f'{name}.{j}' for name,n in sections.items() for j in range(1,n+1)}
assert set(re.findall(r'\(([IVXAB]+\.\d+)\)',raw))==eq
assert len(pages)==int(re.search(r'\\newlabel\{LastPage\}\{\{\}\{(\d+)\}',aux)[1]) and 22<=len(pages)<=34
# Pages, equations, four enumerated assumptions, four numbered statements, figures and appendix subheadings.
counters=list(range(2,len(pages)+1))+[x for y in sections.values() for x in range(1,y+1)]
counters+=[1,2,3,4]*2+[1,2,3]*3
s+=' '+' '.join(str(x) for x in counters)
def thousands(t):
    return t.replace('1,633.','1633.').replace('46,485.','46485.').replace('1,224','1224')
def normal(t):
    # Positive superscripts and the base occasionally share a Poppler token.
    t=thousands(t)
    return re.sub(r'^10([1-5])$',r'10 \1',t.replace('1015d8','10 15d8'),flags=re.M)
s=normal(s.replace('{,}',','))
t=normal(raw)
c=counts(s)
assert c==counts(t),('missing',c-counts(t),'extra',counts(t)-c)
assert '??' not in t and '\ufffd' not in t
decl='AI Assistance Disclosure. Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.'
assert decl in ' '.join(t.split())
from decimal import Decimal as D, getcontext
getcontext().prec=60
def data(path):return list(csv.DictReader(io.StringIO(read(path))))
rows=data('independent/independent-cases.csv')
init=data('cases.csv')
assert len(rows)==len(init)==34
assert sum(r['field']!='EM' for r in rows)==31
assert len(data('polarizations.csv'))==50
origins=collections.defaultdict(set)
def add(label,values):
    for v in values:
        assert v in c,(v,label)
        origins[v].add(label)
def value(label,num,digits):
    f=f'{num:.{digits}f}'
    assert f.replace('-','−') in t,(label,f)
    add(label,[f.lstrip('-')])
def sci(label,number,mant,expo,upper=False):
    m=D(mant)
    if upper: assert 0 < m-number.scaleb(-expo) <= D(1).scaleb(m.as_tuple().exponent),(number,mant,expo)
    else: assert number.scaleb(-expo).quantize(m)==m
    assert mant+'×10'+str(expo).replace('-','−') in ''.join(t.split())
    add(label,[mant,'10',str(abs(expo))])
def field(i,k):return D(rows[i][k])
def ratio(i):return field(i,'prediction_re')/field(i,'signed_absorption_re')
value('Circular enhancement at 0.1',ratio(2),6)
value('Figure 2 annotation at 0.1',ratio(2),2)
value('Circular enhancement at 0.05',ratio(0),3)
value('Circular coefficient at 0.1',field(2,'prediction_re'),8)
sci('Transmission at 0.1',field(2,'signed_absorption_re'),'3.05523',-6)
value('Interference at 0.3',-field(10,'prediction_im'),10)
assert '+0.2773230628' in t
value('Weak extrapolation at 0.3',field(10,'independent_im'),15)
for part in ['re','im']:value('Table II common scattering prediction',field(20,'prediction_'+part),15)
assert all(rows[i]['prediction_re']==rows[20]['prediction_re'] and rows[i]['prediction_im']==rows[20]['prediction_im'] for i in [21,22])
# Verify every complete printed numeric table row in order, including signs, exponents and the field.
def rowtext(x):
    for u,v in [(r'\times','×'),(r'\to','→'),(r'\ii','i'),(r'\mathrm',''),('-', '−')]:x=x.replace(u,v)
    return re.sub(r'[\\{}$^&\s]','',x)
body=''.join(raw.split())
pos=0
for name in table_names:
    for row in read(a/(name+'.tex')).splitlines():
        target=rowtext(row)
        pos=body.index(target,pos)+len(target)
    add('Signed rows from independent-cases.csv via '+name+'.tex',nums(read(a/(name+'.tex'))))
log=read('independent/logs/compare.log')
maximum=max(field(i,'max_host_bit_abs_difference') for i in range(34))
assert field(22,'max_host_bit_abs_difference')==maximum
sci('Refined maximum, 34 cases',maximum,'2.805',-15)
sci('Refined maximum, index 22',maximum,'2.80505',-15)
for name,rg,first,last in [('axial',range(25),'1.59452','2.8051'),('Maxwell',range(25,28),'1.45921','2.62230'),('odd',range(28,34),'1.03694','1.87434')]:
    observed=D(re.search('archived maximum '+name+' (.+)',log)[1])
    sci('Initial '+name+' maximum',observed,first,-11,True)
    sci('Refined '+name+' maximum',max(field(j,'max_host_bit_abs_difference') for j in rg),last,-15,True)
for bits,mant,e in [('256','2.56',-26),('512','7.37',-33)]:
    spread=[D(l.split()[-1]) for l in log.splitlines() if l.startswith('independent ') and l.split()[2]==bits]
    assert len(spread)==3
    sci('Raw finite spread at '+bits+' bits',max(spread),mant,e,True)
sci('Initial polarization closure',D(re.search('50 polarizations, maximum residual (.+)',log)[1]),'3.648',-12,True)
sci('Refined polarization closure',max(map(D,re.findall('refined angular residual (.+)',log))),'4.913',-16,True)
stress=read('independent/logs/stress.log')
numeric=read('independent/logs/numeric.log')
sci('Horizon primitive omitted at 0.01',D(re.search(r'gap \[(\S+)',stress)[1]),'6.0381',-7)
sci('Horizon primitive omitted at 1e-8',D(re.search(r'primitive \[(\S+)',numeric)[1]),'5.64',-19)
assert 'PASS 8 comparisons' in stress and len(re.findall('vs displayed twist',stress))==8
cross=read('logs/cross.log').splitlines()
assert len(cross)==8
sci('Coordinate and twist comparison',max(D(l.split()[-1]) for l in cross),'6.42',-24,True)
assert len(list((root/'logs').glob('*/*_*_*.log')))+len(list((root/'odd_logs').glob('*/*_*_*.log')))==408
assert 'PASS 612 independent finite integrals, 612 rebuilt, 1224 archived' in log
assert 'VERIFIED 24 declarations' in read('lean/proofs.log') and 'REJECTED 24 proof mutations' in read('lean/proofs.log')
assert read('lean/proofs.log').count('version 4.37.1,')==26
assert '175 angular projections' in read('independent/logs/endpoints.log')
add('Analytic and mode constants, angular polynomial, exponents, packet and projection labels',
    '0 1 2 3 4 5 6 7 8 9 10 11 12 14 15 16 18 19 20 22 24 25 26 30 33 35 40 50 81 100 108 350 480'.split())
add('Panel orders and boundary settings in the radial and finite solvers',
    '12 15 19 20 29 30 32 36 37 38 40 48 50 56 64 65 67 69 72 86 88 90 92 104 106 110 144 164 176 208 304 336'.split())
add('Record counts, case indices, precision and proof version',
    '2 3 6 8 19 22 24 25 30 31 33 34 50 175 256 408 512 612 1224 4.37.1'.split())
add('Carrier and output frequency settings, finite stress tests and case grid',
    '0.01 0.0001 0.05 0.1 0.3 0.45'.split())
add('Braga and Jimenez, Eq. (6.8) and Sec. 9.2',['6.8','9.2'])
add('Du et al., spin-up fit, Fig. 9',['9','1.9993'])
add('Date and bibliography',nums(bib))
add('Typeset enumeration, citations, statement, page, figure and equation counters',set(map(str,counters))|set(cites.values()))
for name,txt in figs.items():add('Ticks and labels in '+name,nums(normal(txt)))
assert set(origins)==set(c),set(c)-set(origins)
for p,page in enumerate(pages[1:],2): assert page.startswith('Graviton handedness at null infinity '+str(p)+'\n')
def ledger(name,header,rows):
    file=root/name
    buf=io.StringIO()
    out=csv.writer(buf,delimiter='\t',lineterminator='\n')
    out.writerow(header)
    out.writerows(rows)
    b=buf.getvalue().encode()
    if '--write' in sys.argv:file.write_bytes(b)
    else: assert file.read_bytes()==b,name
def occurrences(text):
    for n,page in enumerate(text.split('\f'),1):
        for i,line in enumerate(page.splitlines(),1):
            for m in re.finditer(rx,line):
                yield n,i,m.start()+1,m[0],line[max(0,m.start()-24):m.end()+24]
header=('page','line','column','numeric_token','context')
ledger('numbers.tsv',header,occurrences(t))
ledger('raw-numbers.tsv',header,occurrences(raw))
ledger('origins.tsv',('numeric_token','count','sources_by_value'),((v,c[v],' | '.join(sorted(origins[v]))) for v in sorted(c)))
print('PDF',hashlib.sha256((root/'manuscript.pdf').read_bytes()).hexdigest())
print('PASS',sum(c.values()),'of',len(nums(t)),'normalized numeric tokens (100%),',sum(v for k,v in c.items() if '.' in k),'decimal or dotted tokens,',len(nums(raw)),'raw tokens,',len(c),'distinct values,',len(pages),'pages')

