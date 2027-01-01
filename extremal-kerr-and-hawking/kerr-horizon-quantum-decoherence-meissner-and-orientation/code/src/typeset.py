"""Reconcile printed tokens with LaTeX, equation counters, and reference records."""
from pathlib import Path
from collections import Counter
import re,sys,subprocess
root=Path(sys.argv[1])
def need(ok,*where):
    if not ok: raise ValueError(where)
def read(name):return (root/name).read_text()
def extract(name):return subprocess.check_output(['pdftotext','-raw',str(root/(name+'.pdf')),'-']).decode()
def nums(s):return re.findall(r'\d+(?:\.\d+)*',s)
pdf=extract('manuscript')
pages=pdf.split('\f')
need(pages.pop()=='' and len(pages)==34,'pages')
for j,page in enumerate(pages[1:],2):need(page.startswith(str(j)+'\n'),j)
data,refs=re.sub(r'\f\d+\n','\n',pdf).split('REFERENCES\n')
# Independently entered numerical bibliographic records in citation order.
records="""2205.06279
2301.00026
2407.02567
2508.20171
2512.20754
2607.07342
109 065031 2024 2311.11461
12 3037 1975
7 959 1976
212 899 1985
2405.00804
11 2026 172 2405.02227
0407050
2012.14869
2608.23878
2501.04773
2610.03762
0004022
2307.07467
2509.00978
2602.09796
2610.39243
185 635 1973
65 3 1973 38 1 1974
193 443 1974
13 198 1976
14 3260 1976
84 1164 2024 2411.13066
2612.34497
2015 3 1510.07674
2022 97 025002 2025
87 2208 2022
1907 2019
2605.23880""".splitlines()
need(nums(refs)==[n for j,row in enumerate(records,1) for n in [str(j),*row.split()]],'references')
aux=read('manuscript.aux')
labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
cites=dict(re.findall(r'\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
need(len(cites)==len(records),'citation count')
source=read('manuscript.tex').split(r'\begin{document}')[1].split(r'\begin{acknowledgments}')[0]
while r'\input{' in source:
    source=re.sub(r'\\input\{([^}]+)\}',lambda m:read(m[1]+'.tex'),source)
for key,rows in re.findall(r'\\newcommand\{\\(\w+rows)\}\{%(.+?)\n\}',read('tables.tex'),re.S):
    source=source.replace('\\'+key,rows)
source=re.sub(r'\\sci\{([^}]+)\}\{([^}]+)\}',r'\1 x 10 ^ \2',source)
source=re.sub(r'\\t?frac(\d)(\d)',r' \1 / \2 ',source)
source=re.sub(r'\\(label|hspace)\{[^}]+\}|\\cmidrule\(lr\)\{[^}]+\}|\\setlength[^\n]+',' ',source)
source=re.sub(r'\\(eqref|ref)\{([^}]+)\}',lambda m:' '+labels[m[2]]+' ',source)
def cite(m):
    n=[cites[x] for x in m[1].split(',')]
    return ' '+(' '.join([n[0],n[-1]]) if len(n)==3 else ' '.join(n))+' '
source=re.sub(r'\\cite\{([^}]+)\}',cite,source)
t=iter(range(1,9))
source=re.sub(r'\\begin\{(theorem|proposition|lemma|corollary)\}',lambda m:' '+str(next(t))+' ',source)
t=iter(range(1,5))
source=re.sub(r'\\item ',lambda m:' '+str(next(t))+' ',source)
# Check numerical labels in each figure separately before expanding the figure.
figs={'sectors':'0 1 2 3 0 0.25 0.5 0.75 1 1 3 0 1 2 3 0 0.25 0.5 0.75 1 1 0 2 8',
      'weights':'0 1 1 1 2 1 1 0 1 0 1 2 0 1 13 25 52 3 4 49 52',
      'latitude':'0 1 2 2.4 0 0.25 0.5 0.75 1 3 5 1 2 3 0 0.05 0.1 1 6 0 3 5'}
for j,(name,labels0) in enumerate(figs.items(),1):
    need(nums(extract(name))==labels0.split(),name,nums(extract(name)))
    source=re.sub(r'\\includegraphics[^\n]+?'+name+r'\.pdf\}',f' {labels0} {j} ',source)
# Poppler sometimes adjoins a power or two indices to a base. Keep the
# extracted spelling and reconcile each such token with the source structure.
source=source.replace('18^2','182').replace('3^2','32').replace('2^2','22').replace('5^2','52').replace('24^2','242')
source=re.sub(r'10\^\{?(\d+)\}?',r'10\1',source)
source=re.sub(r"\\multicolumn\{\d+\}","",source)
src=re.split(r'\\section\{[^}]+\}',source)
doc=re.split(r'\n[IVX]+\. (?=[A-Z ]{6})',data)
need(len(src)==len(doc)==12,len(src),len(doc))
roman='front I II III IV V VI VII VIII IX X XI'.split()
# The number of tags follows from the numbered display environments.
for i,(a,b) in enumerate(zip(src,doc)):
    envs=re.findall(r'\\begin\{(equation|align|gather)\}(.*?)\\end\{\1\}',a,re.S)
    envs=[(k,re.sub(r"\\begin\{(?:cases|pmatrix)\}.*?\\end\{(?:cases|pmatrix)\}","",b,flags=re.S)) for k,b in envs]
    count=sum(1+len(re.findall(r'\\\\',body))-body.count(r'\nonumber') if kind!='equation' else 1 for kind,body in envs)
    tags=' '.join('('+roman[i]+'.'+str(j)+')' for j in range(1,count+1))
    na=Counter(nums(a+' '+tags))
    nb=Counter(nums(b))
    need(na==nb,roman[i],na-nb,nb-na)
    print('MATCH',roman[i],sum(nb.values()),'numeral groups',count,'display tags')
need(read('tables.tex')==Path('tables.tex').read_text(),'table files')
print('MATCH bibliography',len(nums(refs)),'numeral groups in',len(records),'entries')
print('MATCH page counters',len(pages)-1)
print('PASS complete PDF inventory',len(nums(pdf)),'numeral groups',len(re.findall(r'\d',pdf)),'digits')
print('page\tline\ttoken sequence in reading order')
for i,page in enumerate(pages,1):
    for j,line in enumerate(page.split('\n'),1):
        if nums(line):print(i,j,' '.join(nums(line)),sep='\t')
