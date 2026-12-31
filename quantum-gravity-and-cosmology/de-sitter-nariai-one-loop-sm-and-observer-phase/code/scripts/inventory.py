"""Check numeric token multiplicities in the typeset body using the compiled source and three figure extracts."""
from collections import Counter
import re
from pathlib import Path
def read(n):return Path(n).read_text()
def num(t):return re.findall(r'\d+(?:\.\d+)*',t)
tex=read('manuscript.tex').split(r'\begin{document}')[1]
aux=read('manuscript.aux')
pdf=read('raw.txt').split('[1] G. W. Gibbons,')[0]
lab=dict(re.findall(r'\\newlabel{([^}]+)}{{([^}]*)}',aux))
bib=dict(re.findall(r'\\bibcite{([^}]+)}{{([^}]*)}',aux))
tex=re.sub(r'\\(?:eqref|sref|ref)\{(.*?)\}',lambda x:' '+lab[x[1]]+' ',tex)
def cite(m):
    ns=sorted(int(bib[a]) for a in m[1].split(','))
    return ' '+' '.join(str(n) for n in ns if n-1 not in ns or n+1 not in ns)+' '
tex=re.sub(r'\\cite\{(.*?)\}',cite,tex)
tex=re.sub(r'\\label\{.*?\}|\\hspace\{.*?\}|\\setlength[^\n]+|\\rightskip=[^\n]+|\\addlinespace\[.*?\]','',tex)
tex=re.sub(r'\\newcommand\{\\numhead\}.*?\\newcommand\{\\numend\}[^\n]*','',tex,flags=re.S)
tex=re.sub(r'\\[t]?frac(\d)(\d)',r' \1 \2 ',tex)
tex=tex.replace(r'\CP',' C 2 ').replace(r'\powten',' 10 42 ')
cnt=Counter(num(tex))
for typ in ['theorem','definition','proposition','lemma','figure*']:
    for i in range(1,tex.count(r'\begin{'+typ+'}')+1):cnt[str(i)]+=1
for sec in tex.split(r'\section{')[1:]:
    n=sec.count(r'\begin{equation}')
    for body in re.findall(r'\\begin{align}(.*?)\\end{align}',sec,re.S):
        body=re.sub(r'\\substack\{[^\n]+','',body)
        n+=body.count(r'\\')+1-body.count(r'\nonumber')
    for i in range(1,n+1):cnt[str(i)]+=1
for i in range(2,len(pdf.split('\f'))+1):cnt[str(i)]+=1
for nm in ['phase','dipole','lattice']:
    cnt+=Counter(num(read(nm+'.txt')))
actual=Counter(num(pdf))
print('Before bibliography',cnt.total(),actual.total())
print('missing',cnt-actual,'unexpected',actual-cnt)
if cnt!=actual:raise ValueError('token mismatch')
print('PASS exact multiplicity of each token in TeX, generated counters, citations, figures and PDF body')
