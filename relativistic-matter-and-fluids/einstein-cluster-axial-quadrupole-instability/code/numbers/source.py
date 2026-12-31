"""Cross-check digit glyphs in the PDF against a separate count from the TeX sources.
The counter expansion here is specific to this edition, not a general TeX parser.
"""
import re,sys,tarfile,collections
from pathlib import Path
from check import extract
here=Path(__file__).resolve().parent
assert __debug__
_,printed=extract(sys.argv[1])
with tarfile.open(sys.argv[2]) as t:
    s=t.extractfile('manuscript.tex').read().decode().split(r'\begin{document}')[1]
    b=t.extractfile('manuscript.bbl').read().decode().splitlines()[1:]
b='\n'.join(b)
labels={};sequence=[]
for section in s.split(r'\section{')[1:]:
    count=0
    for kind,body in re.findall(r'\\begin\{(equation|align)\}(.*?)\\end\{\1\}',section,re.S):
        body=re.sub(r'\\begin\{cases\}.*?\\end\{cases\}','',body,flags=re.S)
        for part in (body.split(r'\\') if kind=='align' else [body]):
            if r'\nonumber' in part: continue
            count+=1
            sequence.append(str(count))
            for label in re.findall(r'\\label\{(.*?)\}',part):
                labels[label]=str(count)
for kind in ['figure','theorem','propA','cert','experiment']:
    for n,body in enumerate(re.findall(r'\\begin\{'+kind+r'\}(.*?)\\end\{'+kind+r'\}',s,re.S),1):
        sequence.append(str(n))
        for label in re.findall(r'\\label\{(.*?)\}',body):labels.setdefault(label,str(n))
sequence.extend(map(str,range(1,1+s.count(r'\item'))))
sequence.extend(map(str,range(2,36)))
keys=re.findall(r'\\bibitem\{(.*?)\}',b)
for n in range(1,len(keys)+1):sequence.append(str(n))
for group in re.findall(r'\\cite\{(.*?)\}',s):
    for k in group.split(','):sequence.append(str(keys.index(k)+1))
for k in re.findall(r'\\eqref\{(.*?)\}',s):sequence.append(labels[k])
for k in re.findall(r'\\ref\{(.*?)\}',s):sequence.append(labels.get(k,'')) # others use Roman section or table numbers
s=re.sub(r'\\(?:includegraphics|setlength)[^\n]*','',s)
b=re.sub(r'\\href\{[^}]+\}','',b)
figure_labels=[]
for p in (here.parent/'figures').glob('*.tex'):
    for line in p.read_text().splitlines():
        if line.startswith(r'\node['):figure_labels.append(line.split(') {',1)[1])
expected=collections.Counter(re.findall('[0-9]',s+b+''.join(sequence+figure_labels)))
print('Source',sorted(expected.items()),'\nPDF   ',sorted(printed.items()))
assert expected==printed,(expected-printed,printed-expected)
print('Source digit cross-check PASS',sum(printed.values()))
