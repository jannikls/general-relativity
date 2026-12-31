"""Reconcile every decimal digit run in a Poppler -raw extraction.

Run in an empty directory containing raw, manuscript.tex, manuscript.aux,
manuscript.bbl and references.bib, with the evidence files described in
README.md. Produces numbers.tsv. All assertions must be enabled.
"""
import re
from collections import Counter
from pathlib import Path
import ast
import csv

if not __debug__:
    raise SystemExit("Assertions required")
def read(name):
    return Path(name).read_text(encoding="utf-8")
def runs(text):
    return re.findall(r'[0-9]+', text)
raw=read("raw")
source=read("manuscript.tex")
aux=read("manuscript.aux")
exact=read("exact.txt")
other=read("independent.txt")
lean=read("lean.txt")
provenance=read("provenance.txt")
ball=read("balls.dat").split()
rank=read("rank.dat").splitlines()
labels=dict(re.findall(r"\\newlabel{([^}]+)}{{([^}]*)}",aux))
bibnums=dict(re.findall(r"\\bibcite{([^}]+)}{{([0-9]+)}",aux))
assert len(bibnums)==21
assert r'\newlabel{LastPage}{{}{30}' in aux
assert not re.search(r"\?\?|\ufffd",raw)
# Remove page folios after verifying them. Keep positions for the inventory.
records=[]
pages=raw.rstrip("\f").split("\f")
assert len(pages)==30
lines=[]
for pg,text in enumerate(pages,1):
    for line,s in enumerate(text.splitlines(),1):
        if line==1 and pg>1:
            assert s.strip()==str(pg)
            records.append((pg,line,1,s.strip(),"folio","LastPage",""))
        else:
            lines.append((pg,line,s))
# Reconcile the printed equation tags and every in-text reference with
# the equation numbering sequence and named entries in the aux file.
limits=[5,0,12,10,13,10,10,14,14,16,12,16,12,3,0]
tags=Counter(f'{n}.{k}' for n,end in enumerate(limits,1) for k in range(1,end+1))
tags.update(labels[l] for l in re.findall(r"\\eqref{([^}]+)}",source))
actual=Counter(re.findall(r'\(([0-9]+\.[0-9]+)\)',raw))
for v in ('30.36','30.37'):
    assert actual.pop(v)==source.count('('+v+')')+read("manuscript.bbl").count('('+v+')')
assert actual==tags,(actual-tags,tags-actual)

# Build independent expected token multisets from the typesetting source.
# Floats and fraction layout can permute terms. No digit strings are dropped.
tex=source.split(r"\begin{document}")[1].split(r"\begin{acknowledgments}")[0]
tex=re.sub(r'\\includegraphics\[[^]]+\]{[^}]+}', '',tex)
tex=re.sub(r'\\begin{tabular}[^\n]*', '',tex)
tex=re.sub(r'\\hspace{\d+mm}', '',tex)
tex=re.sub(r'\\label{[^}]+}', '',tex)
tex=re.sub(r'\\(?:eqref|ref){([^}]+)}',lambda m:labels[m[1]],tex)
tex=re.sub(r'\\cite{([^}]+)}',lambda m:','.join(bibnums[t] for t in m[1].split(',')),tex)
tex=re.sub(r'\\tfrac(\d)(\d)',r'\1 \2',tex)
sections=re.split(r'\\section{',tex)
assert len(sections)==16
expected=[Counter(runs(v)) for v in sections]
for n,end in enumerate(limits,1):
    for k in range(1,end+1):
        expected[n].update([str(n),str(k)])
# Definition, lemma, proposition and figure counters. Roman labels and
# lettered main theorems carry no decimal digits.
for sec,values in {1:[1],3:[1,1],4:[2],5:[3],6:[4],7:[5,2],11:[6],12:[7,3],13:[8]}.items():
    expected[sec].update(map(str,values))
expected[3].update(['1','2','3','4']*3+['2']*3)
expected[7].update('01 02 03 12 13 23 14 30 01 02 03 12 13 23 30 30'.split())
expected[12].update('0 3 1 3 1 1 0 14 4 3 0 3'.split())

# Bibliography uses cited order, and a linked title has no printed URL.
bbl=read('manuscript.bbl').split(r'\bibitem{')[1:]
assert len(bbl)==21
expected.append(Counter())
bib_tokens=[]
for idx,item in enumerate(bbl,1):
    key,visible=item.split('}',1)
    assert bibnums[key]==str(idx)
    visible=re.sub(r'\\href{[^}]+}', '',visible)
    bib_tokens.extend([str(idx)]+runs(visible))
expected[16].update(bib_tokens)
ids='1810.08183 2010.02925 2109.07866 2012.02479 2103.16441 2110.02293 2210.16339 2303.04631 2404.03195 2406.14601 2504.07224 2411.04774 2505.03887 2611.30242 0812.1232 gr-qc/0212085 gr-qc/0310070 gr-qc/0606015'.split()
assert sorted(re.findall(r'arXiv:((?:gr-qc/)?\d+(?:\.\d+)?)',raw))==sorted(ids)
assert all('abs/'+v in read('references.bib') for v in ids)
for entry in ('245–251 (1979)','130–152 (1978)','462–463','(30.37)','30.6'):
    assert entry in raw

# Each section has its own certified evidence. In addition to occurrence
# balancing we require the exact quantities below from the original records.
typei=read('GENERAL_TYPE_I_PROLONGATION.md')
kerr=read('LEROY_AND_KERR_CLOSURE.md')
blocks={n:exact.split('BEGIN logs/'+n+'.log\n')[1].split('END logs/')[0]
        for n in ('general','frame','next','aligned','regular','leroy','one','check','tower','jac','adapt','rank')}
for txt in ('16*m*(m - 1)**4/81','-c**4*(m - 1)**3/24','c**6*m*(m - 1)**4/16',
            'back substitution verified on 28 rows','planar squarefree degree 71',
            'Lie gcd k^2 - 1','nonzero 48','obstruction 224 degree 2',
            'all 1200 rank entries verified','ranks at -1 18 14',
            'constant -1 inconsistent residual gap 4','all 60 quantities independently computed',
            '36 independent background identities','24 first derivatives, 24 principal and 12 weight',
            'coordinate Riemann 36 symmetric, zero at Q=0','including Jacobi 59'):
    assert txt in other,txt
assert '(391, 1), (7, 2), (5, 9)' in other
assert 'n = (1,2,2,3,19,18,391,7,5)' in raw
assert 'µ = (1,1,1,1,1,1,1,2,9)' in raw or 'μ = (1,1,1,1,1,1,1,2,9)' in raw
assert '72*X**2*a**2*rp*tp' in blocks['one']
assert 'h**3*(h + 1)**3' in blocks['rank']
assert 'all 36 derivative pullbacks passed' in blocks['adapt']
assert 'all 24 bracket pullbacks passed' in blocks['adapt']
assert 'sizes 47 ' in blocks['tower']
assert blocks['jac'].count('1\n-1\nG[1]=1')==2
assert other.count('B[1]=1\n1\n-1')==2
assert other.count('all 59 verified up to rational units, inverse verified')==2
assert 'both Singular inputs identical' in exact and 'all passed, Arb tables reproduced' in exact
jet=blocks['regular']
assert jet.count('rank before 21 21 after 25 25')==2
assert jet.count('differentiated system nonzero residuals 0')==2
assert other.count('all 52 values and 208 derivatives compatible')==2
assert [int(i) for i in re.findall(r'H commutator residuals (\d+) of 30',jet)]==[14,30]
for n,line in zip([14,30],re.findall('bracket failures .*',other),strict=True):
    support=ast.literal_eval(line.split('support ')[1])
    assert len(set(support))==len(support)==n
    assert all(0<=i<j<4 and 0<=r<5 for i,j,r in support)
    if n==14:
        assert all((r%2==0)==((i,j) in ((0,3),(1,2))) for i,j,r in support)
assert len(ball)==758 and ball[:2]==['25','5']
compact=re.sub(r'\s','',raw).replace('−','-')
for value in [ball[627],ball[-1]]:
    assert value in jet and value in other
    assert value.replace('/','') in compact
for point in re.findall(r'^point \[(.*?)] rank',jet,re.M):
    assert point.startswith('2, 4, ')
    assert '('+point[6:].replace(' ','')+')' in compact
for prog,short in [(jet,'0,...,11'),(blocks['rank'],'0,...,8')]:
    nums=ast.literal_eval(re.search(r'^rows (\[.*?\]) det|^row set (\(.*?\)) ',prog,re.M)[1 if prog is jet else 2])
    end=int(short.split(',')[-1])
    assert list(nums[:end+1])==list(range(end+1))
    assert short+','+','.join(map(str,nums[end+1:])) in compact
assert [v.split()[0] for v in rank]==['3','7/11','-4/3']
assert all(len(v.split())==401 for v in rank)
assert 'h=3,7/11,-4/3' in compact
for key,num in [('primary',54),('corrected',54),('special',31),('obstructions',40)]:
    assert f'{key} {num} / {num} ' in provenance
assert '4.37.1,' in lean
assert len(set(re.findall(r"'WDC\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]",lean)))==49
assert other.count('hypotheses and negated conclusion give 1')==49
mutants=[re.findall(r'^'+f+r'\.lean:(\d+):.*error: unsolved goals',lean,re.M) for f in ('Mut','Extra')]
assert [len(set(v)) for v in mutants]==[18,32] and set(mutants[0])<=set(mutants[1])
assert sum(map(len,mutants))==50
names=re.findall(r'^theorem (\w+)',read('Checks.lean'),re.M)
assert (len(names),names.index('leroyCross'),names.index('cramerU'))==(49,26,36)
for i,version in enumerate(['3.6.0','3.0.1','3.0.1'],1):
    log=read(f'arb-{i}.txt')
    assert log.count(' rejected')==4
    for prec in (256,512):
        assert f'FLINT {version} prec {prec} zero inclusions 901 nonzero exclusions 389' in log
assert 'prec-65' in read('balls.cpp')
assert other.count('7*128+5=901, 3*128+5=389')==2
for bits,acc in [(256,234),(512,490)]:
    assert re.search(fr'{bits} 125 solve enclosures, determinants and defect rel bits \[\d+, {acc},',other)
assert compact.count('901/389')==6
assert '5+7·128=901' in compact and '5+3·128=389' in compact

# The independent reference lists below describe the allowed numerical
# vocabulary in each section, along with indices and small derived counts.
supports=[
 ('date and jet defects', '31 2026 14 30'),
 ('definitions, invariants, jets and textbook', '0 1 2 3 4 6 14 30 37 462 463'),
 ('GHP equation range','8 15'),
 ('pencil and polarized spin calculation','0 1 2 3 4 5 6 12 16 81'),
 ('alternating slots and curvature','0 1 2 3 4 10 12 14 18 26 48 60 168 288 720'),
 ('frame and autonomous system','0 1 2 3 4 5 6 9 10 12 18 22 27 28 36 42 54 63 432 1080 4320 00 01 02 03 11'),
 ('invariants, Hessian slots and resultant','0 1 2 3 4 5 6 7 9 10 11 12 13 16 18 19 20 22 23 24 27 30 33 71 391 00'),
 ('rational jets and minors',jet.split('unique solution')[0]+' '+ball[-1]+' '+ball[627]+' 01 02 03 12 13 23 14 30 48 52 208 224 251179 5616 5 6'),
 ('Leroy coframe, slots and source equations','0 1 2 3 4 6 10 11 12 13 23 30 36 37 01 0202 0102 0231 0131 1313'),
 ('optical table and weighted brackets','0 1 2 3 4 6 12 24 36'),
 ('perturbed slots and two curls','0 1 2 3 4 6'),
 ('one-sided reduction','0 1 2 3 4 6 7 9 16 72'),
 ('two-sided rank and row selection',blocks['rank']+' 0 1 2 3 4 6 12 14 18 20 28'),
 ('Kerr generators and units','0 1 2 3 4 5 6 12 20 24 36 42 47 48 59 60'),
 ('verification records','0 1 2 3 4 5 6 7 9 11 12 14 16 18 20 22 24 25 26 28 31 32 36 37 40 49 50 52 54 65 125 128 208 234 256 389 490 512 901 1200'),
 ('residual problem','0 25'),
 ('bibliography',' '.join(bib_tokens))]
roman='I II III IV V VI VII VIII IX X XI XII XIII XIV XV'.split()
observed=[Counter() for v in expected]
section=0
printed_bib=[]
unmatched=[]
for pg,line,s in lines:
    start=re.match(r"^([IVX]+)\. [A-Z]{2,}",s)
    if start:
        section+=1
        assert roman[section-1]==start[1]
    if s.startswith('[1] H. Stephani'):section=16
    num_map={}
    if section<16:
        for m in re.finditer(r'\b(Definition|Proposition|Lemma|FIG\.|Figure) (\d+)',s):
            if m[1]=='Definition':assert m[2]==labels['copy']
            elif m[1] in ('FIG.','Figure'):assert m[2] in [labels[k] for k in ('figpen','figbr','figclosure')]
            else:assert 1<=int(m[2])<=8
            num_map[m.start(2)]='structure counter'
        for m in re.finditer(r'\(([0-9]+\.[0-9]+)\)',s):
            if m[1] in tags:
                num_map.update(dict.fromkeys(range(*m.span()),'equation counter or reference'))
        if section in (1,2,8):
            for m in re.finditer(r'\[([0-9, ]+)\]',s):
                assert all(n in bibnums.values() for n in runs(m[1]))
                num_map.update(dict.fromkeys(range(*m.span()),'citation'))
    else:
        printed_bib.extend(runs(s))
    for j,m in enumerate(re.finditer(r'[0-9]+',s),1):
        value=m[0]
        observed[section][value]+=1
        role=num_map.get(m.start(),supports[section][0])
        if m.start() not in num_map and value not in runs(supports[section][1]):
            unmatched.append((section,value,s))
        records.append((pg,line,j,value,role,section,s))
assert printed_bib==bib_tokens
for sec,(a,b) in enumerate(zip(observed,expected)):
    if a!=b:print('section',sec,'excess',a-b,'missing',b-a)
print('unsupported',unmatched)
assert expected==observed and not unmatched
assert len(records)==len(runs(raw))
with open('numbers.tsv','w',encoding='utf-8',newline='') as f:
    out=csv.writer(f,delimiter='\t',lineterminator='\n')
    out.writerow(['page','line','position','digits','reference','section','text'])
    out.writerows(sorted(records))
print('All',len(records),'digit runs reconciled. Section counts',[sum(c.values()) for c in observed])
print('All 30 pages,',sum(tags.values()),'equation and reference pairs, 21 bibliography entries, 18 preprint identifiers.')
print('Exact jet and minor comparisons, symbolic and formal records, six ball checks passed.')
