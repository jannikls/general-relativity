"""Reconcile pdftotext -raw tokens with the built article and its sources."""
from pathlib import Path
import re,sys,subprocess,csv,io,collections
if not __debug__: raise RuntimeError('Assertions required')
folder=Path(sys.argv[1])
root=Path(__file__).resolve().parents[1]
def extract(path):
    return subprocess.check_output(['pdftotext','-raw','-enc','UTF-8',str(path),'-']).decode()
def read(ext):return (folder/('manuscript.'+ext)).read_text()
raw=extract(folder/'manuscript.pdf')
assert not any(ord(c)<32 and c not in '\n\f\t' for c in raw)
assert '??' not in raw
rx=re.compile(r'[0-9]+(?:\.[0-9]+)*')
def nums(s):return rx.findall(s)
pages=raw.rstrip('\n\f').split('\f')
pdf=[]
for i,p in enumerate(pages,1):
    if i>1: assert p.splitlines()[0].strip()==str(i)
    for j,line in enumerate(p.splitlines(),1):
        for m in rx.finditer(line):
            pdf.append((i,j,m.start()+1,m[0],line))
src=read('tex')
bbl=read('bbl')
aux=read('aux')
refs=dict(re.findall(r'^\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux,re.M))
cites={k:int(n) for k,n in re.findall(r'^\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux,re.M)}
assert len(cites)==54 and list(cites)==re.findall(r'\\bibitem\{(\w+)\}',bbl)
expected=collections.defaultdict(list)
def add(kind,loc,s):
    for tok in nums(s): expected[tok].append((kind,str(loc)))
def gen(kind,n):
    for i in range(1,n+1):add(kind,i,str(i))
for i in range(2,len(pages)+1):add('folio',i,str(i))
for name in ['envelope','separation','widths']:
    txt=extract(folder/'figures'/(name+'.pdf'))
    assert ' '.join(nums(txt)) in ' '.join(nums(raw))
    add('figure',name,txt)
gen('figure caption',src.count(r'\begin{figure}'))
gen('theorem',len(re.findall(r'\\begin\{(?:theorem|proposition|lemma|corollary)\}',src)))
for i,lst in enumerate(re.findall(r'\\begin\{enumerate\}(.*?)\\end\{enumerate\}',src,re.S)):
    gen('item '+str(i+1),lst.count(r'\item'))
for part,body in enumerate(src.split(r'\section{')[1:],1):
    if part>=10: gen('appendix subsection '+str(part),body.count(r'\subsection{'))
    count=0
    for env,eq in re.findall(r'\\begin\{(equation|align)\}(.*?)\\end\{\1\}',body,re.S):
        count+=(1 if env=='equation' else 1+eq.count(r'\\')-eq.count(r'\nonumber'))
    gen('equation in section '+str(part),count)
gen('bibliography item',len(cites))
for j,line in enumerate(bbl.splitlines(),1):
    if r'\begin{thebibliography}' in line: continue
    add('bibliography',j,re.sub(r'\\href\{[^}]*\}|\\bibitem\{[^}]*\}','',line))
for j,line in enumerate(src.splitlines(),1):
    if j<=src[:src.index(r'\begin{document}')].count('\n'):continue
    for keys in re.findall(r'\\cite\{([^}]+)\}',line):
        v=sorted(cites[k] for k in keys.split(','))
        if len(v)>2 and v==list(range(v[0],v[-1]+1)):v=[v[0],v[-1]]
        add('citation',j,' '.join(map(str,v)))
    for k in re.findall(r'\\(?:ref|ssec|seq|eqref)\{([^}]+)\}',line):
        add('reference',j,refs[k])
    clean=re.sub(r'\\(?:ref|ssec|seq|eqref|label|cite)\{[^}]+\}|\\includegraphics.*','',line)
    clean=re.sub(r'\\t?frac(\d)(\d)',r'\1 \2',clean)
    # Adjacent base and superscript are joined by the raw extractor.
    clean=clean.replace('2^{1/3}','21/3').replace('10^5','105').replace('2^{64-P}','264-P').replace('2^{32-P}','232-P')
    add('source',j,clean)
obs=collections.Counter(t[3] for t in pdf)
want=collections.Counter({k:len(v) for k,v in expected.items()})
print(len(pages),'pages,',len(pdf),'numeric tokens,',sum(want.values()),'expected')
if want!=obs:
    print('Unexpected',obs-want,'absent',want-obs)
    for t in (obs-want):
        if len(t)>1: print(t,[l[:86] for _,_,_,k,l in pdf if k==t][:4])
    raise ValueError('Inventory discrepancy')
b=io.StringIO()
writer=csv.writer(b,delimiter='\t',lineterminator='\n')
writer.writerow(['index','page','line','column','token','context'])
for idx,row in enumerate(pdf,1):
    writer.writerow([idx,*row])
ledger=root/'data/numerals.tsv'
if '--record' in sys.argv:ledger.write_text(b.getvalue())
assert ledger.read_text()==b.getvalue()
print('PASS inventory and positions',len(pdf),'of',len(pdf))

# Each source or figure decimal must retain its sign. Match contiguous
# tabular rows separately, including the two unnumbered witnesses.
def signed(text):
    return [('-' if text[:m.start()].rstrip().endswith(('-','−')) else '')+m[0]
            for m in rx.finditer(text) if '.' in m[0]]
source_dec=signed(src.split(r'\begin{document}')[1])
for name in ['envelope','separation','widths']:
    source_dec+=signed(extract(folder/'figures'/(name+'.pdf')))
source_dec+=signed(re.sub(r'\\href\{[^}]*\}','',bbl))
actual=signed(raw)
a,b=map(collections.Counter,[source_dec,actual])
assert a==b,(a-b,b-a)
for table in re.findall(r'\\begin\{tabular\}(.*?)\\end\{tabular\}',src,re.S):
    ds=signed(table)
    if ds:assert any(actual[i:i+len(ds)]==ds for i in range(len(actual))),ds
print('PASS signed decimal and dotted tokens',len(actual))
body_rows=[str(j)+'\t'+' '.join(signed(l)) for j,l in enumerate(src.splitlines(),1)
           if j>src[:src.index(r'\begin{document}')].count('\n') and signed(l)]
body_path=root/'data/printed.tsv'
text='line\tsigned_tokens\n'+'\n'.join(body_rows)+'\n'
if '--record' in sys.argv: body_path.write_text(text)
assert body_path.read_text()==text
# Independent check of the bibliography order and literal arXiv identifiers.
assert re.findall(r'arXiv:(\d{4}\.\d+)',raw)==re.findall(r'arXiv:(\d{4}\.\d+)',bbl)
print('PASS decimal rows and arXiv identifiers')
