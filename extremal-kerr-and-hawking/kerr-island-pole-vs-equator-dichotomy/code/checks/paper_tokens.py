"""Cross-reference every extracted numeric occurrence to a source or typesetting convention.
Usage: python3 -B checks/paper_tokens.py path-to-PDF path-to-unpacked-article
Output: a tab-separated occurrence ledger on stdout. Poppler pdftotext is required.
"""
import re,sys,subprocess
from pathlib import Path
from collections import Counter,defaultdict
from hashlib import sha256
if not __debug__:raise RuntimeError('Assertions required')
pdf=Path(sys.argv[1])
article=Path(sys.argv[2])
root=Path(__file__).resolve().parents[1]
def extract(mode):
    return subprocess.check_output(['pdftotext',*mode,str(pdf),'-']).decode('utf-8')
layout=extract(['-layout'])
flow=extract([])
rx=re.compile(r'[0-9]+(?:\.[0-9]+)*')
def tokens(s):
    assert not any(c.isdecimal() and not c.isascii() for c in s)
    return rx.findall(s)
pages=layout.split('\f')
other=flow.split('\f')
assert pages[-1].strip()==other[-1].strip()==''
pages.pop();other.pop()
assert len(pages)==len(other)
def index(paths):
    out=defaultdict(list)
    for p in paths:
        for i,line in enumerate(p.read_text().splitlines(),1):
            line=line.split('%',1)[0] if r'\%' not in line else line
            for z in set(tokens(line)):out[z].append((p.name,i,line))
    return out
tex=index([article/'manuscript.tex'])
bib=index([article/'manuscript.bbl'])
fig=index(sorted((root/'figures').glob('*.tex')))
assert Counter(tokens(layout))==Counter(tokens(flow))
# A numeric run can include superscripts when Poppler flattens the baseline.
anchors=[79,107,130,144,184,227,264,300,342,379,414,450,476,502,537,567,600,644,678,701,729,752,785,824,864,904,933,975,998,1007,1010]
from functools import lru_cache
@lru_cache(maxsize=4096)
def words(s):return set(re.findall('[A-Za-z]{3,}',s.lower()))
def resolve(pageno,line,m,reference):
    z=m[0]
    if line.strip()==str(pageno):return 'pagination','page '+z
    if pageno==25 and z in ('20','30') and line[m.start()-1:m.start()]=='h':
        assert any('h_0^'+z[0] in v[2] for v in tex['0'])
        return 'math','step h subscript zero to power '+z[0]
    if pageno==27 and z=='252':
        assert '252' in line and any(r'25^2' in v[2] for v in tex['25'])
        return 'math','25 squared, angular derivative bound'
    if (pageno,z) in [(13,'105'),(19,'104')]:
        assert 'D' in line and any('10^'+z[-1] in v[2] for v in fig['10'])
        return 'figure','10 to power '+z[-1]
    if pageno==19 and '◦' in line and z in ('0','15','30','45','60','75','90'):
        assert any('0,15,...,90' in v[2] for v in fig['15'])
        return 'figure','colatitude ticks'
    if reference and re.match(r'\s*\['+re.escape(z)+r'\]',line) and line[:m.start()].strip()=='[':
        assert 1<=int(z)<=len(re.findall(r'\\bibitem\{',(article/'manuscript.bbl').read_text()))
        return 'bibliography','entry '+z
    l=line[:m.start()]
    if re.search(r'\([IVXABCD]+\.$',l) and line[m.end():].startswith(')'):
        return 'equation','section numbering '+l.split('(')[-1]+z
    if re.search(r'\[[\d, –-]*$',l) and re.match(r'[\d, –-]*\]',line[m.end():]) and z.isdigit() and 1<=int(z)<=30:
        return 'citation','entry '+z
    if pageno in (2,13,19) and z in fig and (z not in tex or '◦' in line or '0.84 ' in line or '0.8715 ' in line or (pageno==13 and not re.search('[a-zA-Z]',line))):
        pool=fig[z];kind='figure'
    elif (reference or z not in tex) and z in bib:
        pool=bib[z];kind='bibliography'
    elif z in tex:
        pool=tex[z];kind='article'
    else:
        raise ValueError((pageno,line,z))

    # Prefer the source line with the most context in common for repeated constants.
    name,idx,_=max(pool,key=lambda v:(len(words(v[2])&words(line)),-abs(v[1]-anchors[pageno-1])))
    return kind,name+':'+str(idx)
print('page\tline\tcolumn\ttoken\tclass\tsource')
seen=Counter();total=0;ref=False
for p,page in enumerate(pages,1):
    assert Counter(tokens(page))==Counter(tokens(other[p-1])),p
    for i,line in enumerate(page.splitlines(),1):
        if '[1] N. Engelhardt' in line:ref=True
        for match in rx.finditer(line):
            k,origin=resolve(p,line,match,ref)
            print(p,i,match.start()+1,match[0],k,origin,sep='\t')
            seen[k]+=1;total+=1
assert total==len(tokens(layout))==len(tokens(flow))
assert '??' not in layout and '\ufffd' not in layout
for t in ['0.85456','0.87175','0.89535','0.91825','0.93111','0.94847']:
    assert tokens(pages[0]).count(t)==tokens(pages[1]).count(t)==1
for t in ['−5.8266×10−7','−5.1414×10−4']:
    assert t in layout
print('SHA256',sha256(pdf.read_bytes()).hexdigest(),file=sys.stderr)
print(len(pages),'pages, numeric occurrences',total,'of',len(tokens(layout)),dict(seen),file=sys.stderr)
print('Both extraction modes agree page by page. No unclassified tokens.',file=sys.stderr)
