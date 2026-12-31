"""Reconcile all decimal and integer strings in Poppler raw text with the typesetting inputs."""
from pathlib import Path
from collections import Counter
import re, subprocess, sys
assert __debug__
root=Path(sys.argv[1])
def read(name):return (root/name).read_text()
def extract(path):
    return subprocess.check_output(['pdftotext','-raw',str(path),'-']).decode()
def numbers(s):
    return re.findall(r'[0-9]+(?:\.[0-9]+)?|(?<![IVX0-9])\.[0-9]+',s)
paper=extract(root/'manuscript.pdf')
pages=paper.rstrip('\n\f').split('\f')
tex=read('manuscript.tex').split(r'\begin{document}')[1]
aux=read('manuscript.aux')
bbl=read('manuscript.bbl')
refs=dict(re.findall(r'\\newlabel{([^}]+)}{{([^}]*)}',aux))
bib=dict(re.findall(r'\\bibcite{([^}]+)}{{(\d+)}',aux))
sources={}
def add(group,s):
    sources[group]=Counter(numbers(s))
def seq(n,start=1):
    return ' '.join(map(str,range(start,n+1)))
def cite(m):
    ids=sorted(int(bib[key]) for key in m[1].split(','))
    assert ids==list(range(ids[0],ids[-1]+1))
    return ' '+str(ids[0])+(' '+str(ids[-1]) if len(ids)>1 else '')+' '
add('pages',seq(len(pages),2))
add('references',' '.join(refs[k] for k in re.findall(r'\\(?:eq)?ref{([^}]+)}',tex)))
add('citations',' '.join(cite(m) for m in re.finditer(r'\\cite{([^}]+)}',tex)))
add('bibliography',seq(len(bib))+' '+re.sub(r'\\href{[^}]+}|\\bibitem{[^}]+}|\\begin{thebibliography}\{99\}', ' ',bbl))
add('theorem numbers',seq(len(re.findall(r'\\begin{(?:lemma|definition|remark|proposition|theorem)}',tex))))
add('figure numbers',seq(tex.count(r'\begin{figure}')))
eq=[]
for section in tex.split(r'\section{')[1:]:
    count=section.count(r'\begin{equation}')
    for block in re.findall(r'\\begin{align}(.*?)\\end{align}',section,re.S):
        simple=re.sub(r'\\begin{aligned}.*?\\end{aligned}', '',block,flags=re.S)
        count+=simple.count(r'\\')+1-simple.count(r'\notag')
    eq.append(count)
add('equation numbers',' '.join(seq(n) for n in eq))
print('Equation counts by section',eq)
add('figure labels',' '.join(extract(root/name) for name in re.findall(r'\\includegraphics\[.*?\]{(.*?)}',tex)))
tex=re.sub(r'\\includegraphics\[.*?\]{.*?}|\\(?:eqref|ref|label|cite){[^}]+}|\[-?\d+pt\]|\\multicolumn{\d+}', ' ',tex)
tex=tex.replace(r'\texorpdfstring{$\Z_2$}{Z2}','Z2').replace(r'\half',' 1 2 ')
tex=tex.replace(r'\tfrac12',' 1 2 ').replace(r'\frac12',' 1 2 ')
tex=tex.replace(r'\frac45',' 4 5 ')
# Positive powers of literal numeric bases have joined glyph runs in raw text.
tex=re.sub(r'(?<![_0-9])10\^\{?([0-9]+)\}?',r'10\1 ',tex)
tex=tex.replace(r'C\,2^4','C 24 ')
add('body',tex)
target=sum(sources.values(),Counter())
seen=Counter(numbers(paper))
print({k:v.total() for k,v in sources.items()})
print('PDF',seen.total(),'input',target.total())
print('PDF extras',seen-target,'source extras',target-seen)
print('extra digits',Counter(''.join(seen.elements()))-Counter(''.join(target.elements())))
print('missing digits',Counter(''.join(target.elements()))-Counter(''.join(seen.elements())))


assert seen == target
# A raw count includes inseparable runs such as 10 followed by a raised 15.
assert len(pages)==30 and all(p.startswith(str(i)+'\n') for i,p in enumerate(pages[1:],2))
print('Raw numeric tokens',seen.total(),'of',target.total(),'matched')
# In spatial reading order Poppler also coalesces stacked fractions and indices.
# Record each page-specific change as separate source runs versus the printed run.
joins={
    2: ('1 2','12'), 3: ('0 1','01'), 8: ('1 2','12'),
    11: ('1 2 2 1','12 21'), 15: ('2 1 2 3 2 4','21 23 24'),
    16: ('1 2','12'), 25: ('108','10 8')
}
for opts in [[],['-layout']]:
    other=subprocess.check_output(['pdftotext',*opts,str(root/'manuscript.pdf'),'-']).decode()
    alt=other.rstrip('\n\f').split('\f')
    assert len(alt)==len(pages)
    for i,(p,q) in enumerate(zip(pages,alt),1):
        a,b=joins.get(i,('',''))
        assert Counter(numbers(p))+Counter(b.split())==Counter(numbers(q))+Counter(a.split()),i
        assert Counter(re.findall('[0-9]',p))==Counter(re.findall('[0-9]',q))
    print(opts or 'default',len(numbers(other)),'tokens reconciled across',len(alt),'pages')
assert '9.876160035974 < 9.87617' in paper and '4.387529823057 < 4.38754' in paper
assert '360000000/625000 = 576' in paper
assert '(625000,11)' in paper and '(14500000,5)' in paper
digits=re.findall('[0-9]',paper)
print('Digits',len(digits),'matched in all three modes')
print('PASS')
if len(sys.argv)>2:
    rows=['page\tordinal_on_page\traw_token']
    for i,p in enumerate(pages,1):
        rows.extend(f'{i}\t{j}\t{t}' for j,t in enumerate(numbers(p),1))
    Path(sys.argv[2]).write_text('\n'.join(rows)+'\n')
else:
    ledger=Path(__file__).with_name('numbers.tsv')
    if ledger.exists():
        assert ledger.read_text().splitlines()[1:]==[f'{i}\t{j}\t{t}' for i,p in enumerate(pages,1) for j,t in enumerate(numbers(p),1)]
        print('Ordered ledger matched')

