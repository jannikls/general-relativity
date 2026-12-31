"""Verify every visible decimal digit against its source or a generated counter.
Use with a converged build tree and a separate output directory. No scientific code runs.
"""
from pathlib import Path
from collections import Counter
import sys, tempfile, subprocess, re, json, shutil, hashlib
root=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
out.mkdir(exist_ok=True)
pdf=root/'manuscript.pdf'
def readpdf(p,mode='-raw'):
    args=['pdftotext']+([mode] if mode else [])+[str(p),'-']
    return subprocess.check_output(args).decode('utf8')
def digits(s):return ''.join(re.findall(r'[0-9]',s))
def pages(s):return s.rstrip('\n\f').split('\f')
tex,bbl,aux=[(root/('manuscript.'+ext)).read_text() for ext in ['tex','bbl','aux']]
text=readpdf(pdf)
assert '??' not in text and '\ufffd' not in text and '7→' not in text
assert '4Uxy3' in re.sub(r'\s','',text) and 'EA=pu−2ru' in re.sub(r'\s','',text)
pg=pages(text)
# Code each visible source digit by a unique 4-place probe, with no repeated-digit codes.
sources={}
files=['manuscript.tex','manuscript.bbl']
edits={k:{} for k in files}
n=0
for file,s in zip(files,[tex,bbl]):
    boundary=s.index(r'\begin{document}') if file.endswith('tex') else 0
    hide=set(range(boundary))
    for m in re.finditer(r'\\(?:label|cite|bibitem|ref|eqref|href|begin\{thebibliography\})\{[^}]*\}|\\includegraphics\[[^]]+\]|\[\d+pt\]|\.\d+\\linewidth',s):
        hide.update(range(*m.span()))
    for m in re.finditer('[0-9]',s):
        pos=m.start()
        if pos in hide:continue
        n+=1
        if len(set('%04d'%n))==1:n+=1
        code='%04d'%n
        assert len(code)==4
        line=s.count('\n',0,pos)+1
        col=pos-s.rfind('\n',0,pos)
        edits[file][pos]=code
        sources[code]=(m.group(),file,line,col)
probe=[]
with tempfile.TemporaryDirectory(dir=out) as job:
    d=Path(job)
    shutil.copytree(root/'figures',d/'figures')
    for ext in ['bib','bst','out','aux']:
        for f in root.glob('*.'+ext):shutil.copy(f,d)
    for k in range(4):
        for file,s in zip(files,[tex,bbl]):
            modified=list(s)
            for i,c in edits[file].items():modified[i]=c[k]
            (d/file).write_text(''.join(modified))
        subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','manuscript.tex'],
                       cwd=d,stdout=subprocess.DEVNULL,check=True)
        layer=readpdf(d/'manuscript.pdf')
        assert [len(digits(p)) for p in pages(layer)]==[len(digits(p)) for p in pg],k
        probe.append(digits(layer))
trace={}; used=Counter()
for j,m in enumerate(re.finditer('[0-9]',text)):
    tag=''.join(v[j] for v in probe)
    if len(set(tag))==1:
        assert tag==m.group()*4
        continue
    ch,file,line,col=sources[tag]
    assert ch==m.group(),(tag,ch,m.group(),line,col)
    trace[m.start()]=f'{file}:{line}:{col}'
    used[tag]+=1
assert used==Counter(sources.keys()),(len(used),len(sources),[v for k,v in sources.items() if not used[k]][:25])
def record(i,desc):
    assert i not in trace,(i,desc,trace.get(i))
    trace[i]=desc
# Independently extract figure digits and require their complete in-order sequence before the caption.
for j,name in enumerate(['roots','rays','kundt'],1):
    raw=readpdf(root/'figures'/(name+'.pdf'))
    nums=digits(raw)
    end=text.index('FIG. '+str(j)+'.')
    found=list(re.finditer('[0-9]',text[:end]))[-len(nums):]
    assert ''.join(m.group() for m in found)==nums,(name,nums,found)
    for i,m in enumerate(found):record(m.start(),f'figures/{name}.pdf:digit{i+1}')
# Independently enumerate equation tags, including grouped subequations.
normal=['I','II','III','IV','V','VI','VII','VIII','A','B']
equations=[]
for sec,body in zip(normal,re.split(r'\\section\{',tex)[1:],strict=True):
    store=0
    for m in re.finditer(r'\\begin\{(equation|align|gather|subequations)\}(.*?)\\end\{\1\}',body,re.S):
        kind,expr=m.groups()
        count=1 if kind=='equation' else len(re.split(r'\\\\',expr))-expr.count(r'\nonumber')
        if kind=='subequations':
            store+=1
            equations.extend(f'{sec}.{store}'+chr(97+i) for i in range(count))
        else:
            for i in range(count):
                store+=1
                equations.append(f'{sec}.{store}')
labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
cites=dict(re.findall(r'\\bibcite\{([^}]+)\}\{\{([0-9]+)\}',aux))
expected=Counter(equations)
others=Counter()
for key in re.findall(r'\\(?:eqref|ref)\{([^}]+)\}',tex):
    v=labels[key]
    if not digits(v):continue
    if key.startswith('eq:'):expected[v]+=1
    else:others[v]+=1
theorems=len(re.findall(r'\\begin\{(?:theorem|proposition|lemma|corollary)\}',tex))
others.update(str(i) for i in range(1,theorems+1))
others.update(['1']*tex.count(r'\begin{definition}'))
others.update(str(i+1) for i in range(tex.count(r'\begin{figure}')))
for app in tex.split(r'\appendix')[1].split(r'\section{')[1:]:
    others.update(str(i+1) for i in range(app.count(r'\subsection{')))
bib=Counter(cites.values())
for keys in re.findall(r'\\cite\{([^}]+)\}',tex):bib.update(cites[k] for k in keys.split(','))
pos=0
for pn,p in enumerate(pg,1):
    if pn>1:
        assert p.startswith(str(pn)+'\n')
        for k in range(len(str(pn))):record(pos+k,'page:'+str(pn))
    pos+=len(p)+1
def flag(m,description):
    for i in range(m.start(),m.end()):
        if text[i].isdigit():record(i,description)
for m in re.finditer(r'\(([IVXAB]+\.\d+[a-z]?)\)',text):
    v=m.group(1)
    expected[v]-=1
    flag(m,'equation:'+v)
assert not +expected and not -expected,(+expected,-expected)
for m in re.finditer(r'\[[0-9, ]+\]',text):
    for v in re.findall(r'\d+',m.group()):bib[v]-=1
    flag(m,'citation:'+m.group())
assert not +bib and not -bib,(+bib,-bib)
for m in re.finditer(r'\d+',text):
    if m.start() in trace:continue
    left=text[max(m.start()-42,0):m.start()]
    assert re.search(r'(?:[Tt]heorem|Definition|Lemma|Propositions?|Corollary|and|Fig(?:ure|\.)|FIG\.|\n)\s*$',left), (left,m.group(),text[m.end():m.end()+24])
    others[m.group()]-=1
    flag(m,'structure:'+m.group())
assert not +others and not -others,(+others,-others)
assert len(trace)==len(digits(text))
# The raw layout retains the content order of each formula. Decimal fields stay together.
records=[]; p=0; origin=Counter()
for pn,s in enumerate(pg,1):
    for m in re.finditer(r'[0-9]+(?:\.[0-9]+)*',s):
        loc=[trace[i+p] for i in range(*m.span()) if s[i].isdigit()]
        kind=loc[0].split(':')[0]
        if kind=='manuscript.tex':
            section=tex[:sum(map(len,tex.splitlines(keepends=True)[:int(loc[0].split(':')[1])]))].split(r'\section{')[-1].split('}')[0]
            basis='printed input, '+(section if len(section)<95 else 'front matter')
        elif kind=='manuscript.bbl':basis='bibliographic data in references.bib'
        elif kind.startswith('figures/'):basis='independent figure extraction'
        else:basis='generated numbering from structure, labels or citation order'
        origin[kind]+=1
        records.append([pn,s.count('\n',0,m.start())+1,m.group(),','.join(loc),basis])
    p+=len(s)+1
summary=dict(pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),pages=len(pg),tokens=len(records),
             matched_digits=len(trace),literal_digits=len(used),unmatched=0,token_origins=dict(origin))
for mode in ['-layout','']:
    other=pages(readpdf(pdf,mode))
    assert [Counter(digits(s)) for s in pg]==[Counter(digits(s)) for s in other],mode
    summary[mode.lstrip('-') or 'default']=dict(tokens=sum(len(re.findall(r'[0-9]+(?:\.[0-9]+)*',s)) for s in other),page_digit_inventories='matched')
(out/'numerals.tsv').write_text('page\tline\ttoken\tdigit_sources\tbasis\n'+''.join('\t'.join(map(str,row))+'\n' for row in records))
(out/'numbers.json').write_text(json.dumps(summary,indent=2)+'\n')
print(summary)
