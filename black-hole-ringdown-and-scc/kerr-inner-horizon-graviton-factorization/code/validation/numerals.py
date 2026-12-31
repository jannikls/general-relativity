"""Trace every digit in pdftotext -raw output to a source position, float, or counter.
Run with the path to the unpacked and compiled source tree. No digit is skipped.
"""
from pathlib import Path
import subprocess,sys,re,hashlib,json,collections
assert __debug__
base=Path(sys.argv[1])
pdf=base/'manuscript.pdf'
def raw(p):
    return subprocess.check_output(['pdftotext','-raw',str(p),'-'],text=True)
def digits(s):
    return ''.join(re.findall('[0-9]',s))
pages=raw(pdf).split('\f')
assert pages.pop().strip()==''
dest=Path('print-check')
dest.mkdir(exist_ok=True)
aux=(base/'manuscript.aux').read_text()
labels=dict(re.findall(r'\\newlabel\{(.*?)\}\{\{(.*?)\}',aux))
cites=dict(re.findall(r'\\bibcite\{(.*?)\}\{\{(.*?)\}',aux))
text='\f'.join(pages)
positions={m.start():m[0] for m in re.finditer('[0-9]',text)}
trace={}
def assign(pos,s,where):
    assert pos not in trace and positions[pos]==s,(pos,where)
    trace[pos]=where
offset=0
for page,p in enumerate(pages,1):
    if page>1:
        assert p.startswith(str(page)+'\n')
        for k,d in enumerate(str(page)):assign(offset+k,d,'page:'+str(page))
    offset+=len(p)+1
# Counters are computed in source order. Cross references are independently resolved from the auxiliary file.
eqs=[]
sections=iter('I II III IV V VI VII VIII IX X XI XII A B'.split())
theorem=fig=enum=sub=0
in_align=False
streams={'body':[],'bibliography':[]}
stream='body'
blocks=[]
src=(base/'manuscript.tex').read_text().splitlines()
bbl=(base/'manuscript.bbl').read_text().splitlines()
def put(s,source):
    streams[stream].extend((d,source) for d in digits(s))
def number():
    global seq
    seq+=1
    eqs.append((section+'.'+str(seq),'equation:'+str(n)))
def characters(line,file):
    pattern=r'\\(?:eqref|ref)\{[^}]+\}|\\cite(?:\[[^]]+\])?\{[^}]+\}|\\hspace\{[^}]+\}|\\label\{[^}]+\}|\\href\{[^}]+\}|\\bibitem\{[^}]+\}|[0-9]'
    for a in re.finditer(pattern,line):
        tag=a[0]
        if len(tag)==1:
            put(tag,file+':'+str(n)+':'+str(1+a.start()))
        elif tag.startswith((r'\eqref',r'\ref')):
            key=tag.split('{')[1][:-1]
            val=labels[key]
            if tag.startswith(r'\eqref'):eqs.append((val,'eqref:'+key+':'+str(n)))
            else:put(val,'ref:'+key+':'+str(n))
        elif tag.startswith((r'\cite',r'\bibitem')):
            for k in tag.split('{')[1][:-1].split(','):
                put(cites[k],'reference:'+k+':'+str(n))
            put(tag.split('{')[0],'citation-note:'+str(n))
for n,line in enumerate(src,1):
    if n<=src.index(r'\begin{document}')+1:continue
    if line.startswith((r'\renewcommand',r'\setlength')):continue
    if line.startswith(r'\section{'):section=next(sections);seq=0
    if line.startswith(r'\subsection{'):
        if section in ('A','B'):
            sub+=1
            put(str(sub),'appendix-subsection:'+str(n))
    if line.startswith(r'\item '):
        enum+=1
        put(str(enum),'enumeration:'+str(n))
    if re.match(r'\\begin\{(theorem|proposition|lemma)\}',line):
        theorem+=1
        put(str(theorem),'statement:'+str(n))
    if line.startswith((r'\begin{table}',r'\begin{figure}')):
        stream=str(n)
        streams[stream]=[]
        blocks.append([stream,'FIG.' if 'figure' in line else 'TABLE'])
    if line.startswith(r'\includegraphics'):
        f=line.split('{')[-1][:-1]
        for j,d in enumerate(digits(raw(base/f)),1):put(d,f+':'+str(j))
        fig+=1
        blocks[-1].append(len(streams[stream]))
        put(str(fig),'figure:'+str(fig))
        continue
    if line.startswith(r'\begin{align}'):in_align=True
    if in_align and line.endswith(r'\\') and r'\nonumber' not in line:number()
    if line.startswith((r'\end{equation}',r'\end{align}')):
        number()
        in_align=False
    characters(line,'tex')
    if line.startswith((r'\end{table}',r'\end{figure}')):stream='body'
stream='bibliography'
for n,line in enumerate(bbl,1):
    if not line.startswith(r'\begin{thebibliography}'):characters(line,'bbl')
found=list(re.finditer(r'\(([IVX]+|[AB])\.([0-9]+)\)',text))
assert [m[0][1:-1] for m in found]==[a for a,b in eqs],(len(found),len(eqs))
for m,(val,ref) in zip(found,eqs):
    for k,d in enumerate(m[2]):assign(m.start(2)+k,d,ref)
def match(keys,name):
    srcdigits=streams[name]
    got=''.join(positions[k] for k in keys)
    want=''.join(k for k,v in srcdigits)
    if got!=want:
        import difflib
        for tag,i,j,k,l in difflib.SequenceMatcher(None,want,got,autojunk=False).get_opcodes():
            if tag!='equal':
                off=keys[min(k,len(keys)-1)]
                print(name,tag,'source',srcdigits[max(0,i-2):j+2], 'pdf',repr(text[off-16:off+l-k+16]))
        raise ValueError((name,len(want),len(got)))
    for k,(d,s) in zip(keys,srcdigits):assign(k,d,s)
anchors=list(re.finditer(r'^(TABLE [IVX]+\.|FIG\. [0-9]+\.)',text,re.M))
assert len(anchors)==len(blocks)
for anchor,(key,kind,*count) in zip(anchors,blocks):
    assert anchor[0].startswith(kind)
    keys=[p for p in positions if p not in trace]
    start=sum(p<anchor.start() for p in keys)-sum(count)
    match(keys[start:start+len(streams[key])],key)
start=text.index('[1] A. Canli')
match([p for p in positions if p not in trace and p>=start],'bibliography')
match([p for p in positions if p not in trace],'body')
assert set(positions)==set(trace)
offset=0
rows=[]
for page,p in enumerate(pages,1):
    for m in re.finditer(r'[0-9]+(?:\.[0-9]+)*',p):
        coords=[trace[offset+k] for k in range(*m.span()) if p[k].isdigit()]
        context=p[max(0,m.start()-30):m.end()+30].replace('\n',' ').replace('\t',' ')
        rows.append((page,m[0],';'.join(coords),context))
    offset+=len(p)+1
assert sum(len(digits(r[1])) for r in rows)==len(positions)
counts=collections.Counter(v.split(':')[0] for v in trace.values())
summary=dict(pdf=hashlib.sha256(pdf.read_bytes()).hexdigest(),pages=len(pages),tokens=len(rows),digits=len(positions),unmatched=0,digit_origins=dict(counts),equations=sum(t.startswith('equation:') for _,t in eqs))
print(json.dumps(summary,indent=2))
(dest/'counts.json').write_text(json.dumps(summary,indent=2)+'\n')
(dest/'numerals.tsv').write_text('page\ttoken\tdigit origins\treading context\n'+''.join('\t'.join(map(str,row))+'\n' for row in rows))

