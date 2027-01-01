"""Reconcile printed tokens with the numerical tables and reviewed analytic records.
Input is Poppler pdftotext -raw output, with original page breaks.
"""
if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import re,csv,sys
def digits(t):return re.findall(r'\d+(?:\.\d+)?',t)
def signed(t):return re.findall(r'-?\d+(?:\.\d+)?',t.replace('−','-'))
def read(f):return Path(f).read_text()
def ids(s):return re.findall(r'\(([IVX]+|[AB])\.(\d+)\)',s)
pages=read(sys.argv[1]).replace('−','-').split('\f')
if not pages[-1].strip():pages.pop()
assert len(pages)==38
tables=Path(sys.argv[2])
def rows(file):
    for line in (tables/(file+'.tex')).read_text().splitlines():
        # Poppler attaches superscripts such as 10^6 to the preceding mantissa.
        yield re.sub(r'\^\{?(-?\d+)\}?',r'\1',line)
def matches(pg,pattern,files,alphabet):
    pdfrows=re.findall(pattern,pages[pg-1],re.M)
    expect=[x for f in files for x in rows(f)]
    assert len(pdfrows)==len(expect),(pg,len(pdfrows),len(expect))
    for i,(real,ref) in enumerate(zip(pdfrows,expect,strict=True)):
        if alphabet:assert real[0]=='ABCDEFGHI'[i%alphabet]
        assert signed(real)==signed(ref),(pg,real,ref)
        if pg in (26,29):assert real.split()[1] in ref
        for word in ('limit','stop','empty'):
            assert (word in real)==(word in ref)
        if pg in (35,36):assert real.count('×')==ref.count('times')
        for k,line in enumerate(page_lines[pg]):
            if line==real and (pg,k) not in tags:
                tags[pg,k]='generated '+' '.join(files)+' row '+str(i+1)
                break
        else: raise ValueError(real)
tags={}
page_lines={j:p.split('\n') for j,p in enumerate(pages,1)}
matches(21,r'^[0-3] -?\d \d\..*',['bounds'],0)
matches(22,r'^[0-3] -?\d \d\..*',['modes'],0)
matches(26,r'^[A-F] (?:LVK|ET|LISA) .*',['bands'],6)
matches(29,r'^[A-F] (?:LVK|ET|LISA) .*',['trials','signs'],6)
matches(34,r'^[A-I] \d \d \d+ (?:limit|stop).*',['history'],9)
matches(35,r'^[A-I] \d+\.\d+ .*',['projection20','projection21'],9)
matches(36,r'^[A-I] \d+\.\d+ .*',['projection60','projection61'],9)
assert len(tags)==91
# Require matching printed central values and uncertainties, with signs.
receipt=list(csv.DictReader(open('evidence/rounding.tsv'),delimiter='\t'))
assert len(receipt)==438
core=[r['value'] for r in receipt if r['row']=='2,0' and r['table']=='spectrum'][-9:]
pairs=pages[21].split('short display values are')[-1].split('Evaluating at')[0]
assert signed(re.sub(r'\(IX\.5\)','',pairs))==core[:6]
for v in core[-3:]:
    mid,err=v.split(' +/- ')
    mantissa,exponent=err.split('e')
    assert mid+' ±'+mantissa+' ×10'+exponent in pages[22]
# Check the bibliography against a separate byline and title ledger.
refs=read('evidence/records.tsv').splitlines()[1:]
reftext=pages[36][pages[36].index('[1] Stefano'):]+'\n'+pages[37].split('\n',1)[1]
tight=lambda s:re.sub(r'[^a-zA-Z0-9]','',s.replace(' and ', ' ').replace('–','-'))
assert len(refs)==37 and reftext.count('arXiv:')==37
entries=re.split(r'(?m)^\[(\d+)\] ',reftext)[1:]
assert entries[::2]==list(map(str,range(1,39))),entries[::2]
for num,entry in zip(entries[::2],entries[1::2]):
    if num=='19':
        assert digits(entry)==['402','285','298','1985']
        continue
    rec,=[r for r in refs if 'arXiv:'+r.split('\t')[0] in entry]
    ident,date,title,authors=rec.split('\t')
    assert '('+date[-4:]+')' in entry
    assert digits(entry)==digits(authors+' '+title+' '+ident+' '+date[-4:]),(num,entry)
    norm=' '.join(entry.split())
    assert tight(authors) in tight(norm) and tight(title) in tight(norm),(num,norm,rec)
assert 'Cardoso' not in entries[31] and 'Ikeda' in entries[31]
# All printed equation identifiers must resolve to a consecutive series.
eqs={}
for sec,num in ids('\n'.join(pages)):eqs.setdefault(sec,set()).add(int(num))
assert all(a==set(range(1,max(a)+1)) for a in eqs.values())
for j in range(1,39):
    if j>1:
        assert page_lines[j][0]==str(j)
        tags[j,0]='page'
    for k,line in enumerate(page_lines[j]):
        if (j==38 and k) or j==37 and k>=page_lines[j].index(next(l for l in page_lines[j] if l.startswith('[1] Stefano'))):
            tags[j,k]='records.tsv and Leaver publication metadata'
def remainder(j):
    return ' '.join(n for k,line in enumerate(page_lines[j]) if (j,k) not in tags for n in digits(line))
# The analytic worksheet freezes the sequence after review by section.
# Also require literal provenance for coefficients, model inputs and bounds.
review=list(csv.DictReader(open('evidence/analytic.tsv'),delimiter='\t'))
assert len(review)==36
for j,row in enumerate(review,1):
    assert int(row['page'])==j and remainder(j)==row['reviewed sequence'],j
for j in (37,38):assert not remainder(j)
def numbers(*files):
    return {x for f in files for x in digits(read(f))}
g=numbers('lean/Cert.lean','src/exact.py','evidence/geometry.log','evidence/exact.log','evidence/moments.log','evidence/locus.log','src/moments.py')
pn=numbers('src/budget.py','checks/overlap.py','checks/fisher.py','src/fisher_integral.py','reference/t1_fish.txt','lean/Cert.lean','data/fits.txt')
cert=numbers('evidence/rounding.tsv','evidence/constants.log','evidence/roots-full.log','checks/constants.py','checks/tables.py','checks/archive.py','checks/fisher.py','data/fits.txt')
cfg=numbers('src/modes.py','src/family.py','src/infinite.py','src/enclose.py','checks/roots.py','checks/geometry.py','logs/setC-512.jsonl','lean/version.log','lean/check.sh','lean/run.log','lean/Sample.lean','evidence/family.log')
# Decimal normalizations and merged base/superscript glyphs in raw extraction.
other={1:'2027 6.2',2:'9.2',3:'3.53 3.63 4.17 4.24 4.9 4.10 4.13 4.14',5:'6.21',4:'6.1',
       6:'4.24 6.4 6.5 6.2',7:'0.2 0.4 0.6 0.8 0.34 0.36 0.38 0.28 0.3 0.32',
       8:'2.5 1.5 0.0001414725754626678 9.37768 1.000171',10:'3.64 2.1 2.7 2.848 1660',
       12:'802',20:'0.45 0.782 0.0000584 0.000234 0.647 0.000041 0.000164',
       21:'109 106 100 101 102 103 104 105 0.5 1.5 2.5',22:'0.00000164 0.00000654',
       23:'3.15 3.16 2.356',25:'2.5 3.5 255 256',26:'63 0.1',
       29:'0.084',30:'106 105 104 0.25 0.5 0.75',31:'264',
       33:'0.01909 0.4 2.14 31.25 33.3 0.7 1.15 0.5 0.349 0.12 0.409 0.0004 0.002 0.008 0.6',
       34:'0.2 0.6 1000000 1001000 106 0.1 138 4.37',35:'2.5 3.5',36:'2.5 3.5 0.9 3.6'}
for j in range(1,37):
    recorded=set(other.get(j,'').split())
    for item in remainder(j).split():
        if '.' not in item and int(item)<=38:continue
        assert item in recorded|g|pn|cert|cfg,(j,item)
assert [int(t) for t in re.findall(r'^\[(\d+)\]',reftext,re.M)]==list(range(1,39))
# Degree table, with degree -1 printed as a dash.
degree=[s.split('degrees ')[1].split() for s in read('evidence/moments.log').splitlines() if 'degrees ' in s]
assert len(degree)==12
for group in degree[6:]:
    assert ' '.join('–' if a=='-1' else a for a in group) in pages[10]
assert len(list(Path('src').glob('*.py')))==15
assert sum('theorem '==l[:8] for l in read('lean/Cert.lean').splitlines())==137
assert read('lean/Sample.log').strip()=="'Census.exactCensus' does not depend on any axioms"
assert len(read('lean/mut.idx').splitlines())==51
assert sum(l.endswith('refused') for l in read('evidence/public.log').splitlines())==30
total=0
with open(sys.argv[3],'w') as out:
    print('page','extracted line','token in line','digits','basis',sep='\t',file=out)
    for j,L in page_lines.items():
        for k,line in enumerate(L):
            tag=tags.get((j,k))
            for i,num in enumerate(digits(line)):
                if not tag:tag=review[j-1]['topic']
                print(j,k+1,i+1,num,tag,sep='\t',file=out)
                total+=1
assert total==sum(len(digits(p)) for p in pages)
print('PASS',total,'printed numeric tokens across',len(pages),'pages, including',91,'generated data rows and 38 bibliography records')
