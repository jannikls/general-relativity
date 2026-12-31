"""Verify every numeric token in the typeset edition. See README.md."""
from pathlib import Path
from collections import Counter
import csv,io,re,subprocess,sys,os
os.chdir(Path(__file__).resolve().parents[1])
def need(condition,*args):
    if not condition:raise ValueError(args)
def extract(mode):
    return subprocess.check_output(['pdftotext','-enc','UTF-8',mode,'manuscript.pdf','-']).decode()
rx=re.compile(r'[0-9]+(?:\.[0-9]+)*|\.[0-9]+')
layout=extract('-layout')
pages=layout.split('\f')[:-1]
raw=extract('-raw').split('\f')[:-1]
need(len(pages)==len(raw)==37)
dig=lambda x:Counter(re.findall('[0-9]',x))
words={i:[] for i in range(1,len(pages)+1)}
for line in extract('-tsv').splitlines():
    cells=line.split('\t',11)
    if cells[0]=='5':words[int(cells[1])].append(cells[-1])
ranges={int(i):(int(a),int(b)) for i,a,b in (s.split() for s in Path('edition/pages.tsv').read_text().splitlines()[1:])}
tex=Path('edition/manuscript.tex').read_text().splitlines()
bbl=Path('edition/manuscript.bbl').read_text()
references=len(re.findall(r'\\bibitem\{',bbl))
need(references==22)
figures={4:('exterior',{'0','1','0.05','0.10','0.15','0.5'}),
         21:('paths',{'0','1','2','2.15','3.15'}),
         36:('convergence',{'10','6','8','12','14','16'})}
def support(p,g,line,m):
    t=m[0]
    if line.strip()==str(p) and p!=1 and g==page_first:return 'pagination',str(p)
    if p in figures:
        f,vals=figures[p]
        if (p==4 and 168<=g<=174) or (p==21 and 1057<=g<1071) or (p==36 and 1822<=g<1835):
            need(t in vals,p,t)
            return 'figure',f+'.tex'
    pre=line[:m.start()]
    if re.search(r'\([IVX]+$',pre) and t.startswith('.'):
        eq=pre.split('(')[-1]+t
        need('('+eq+')' in layout,eq)
        return 'equation',eq
    if re.search(r'(Theorem|Lemma|Definition|Proposition|Remark|FIG\.|Figure) $',pre) and t!='11.1':
        need(0<int(t)<=16,t)
        return 'counter',pre.split()[-1]+' '+t
    if (p>=36 or (p,j) in ((25,39),(34,8),(35,36),(35,37)) or (p==2 and j>=29)) and re.search(r'\[[\d ,–-]*$',pre) and t.isdigit() and 1<=int(t)<=references and re.match(r'[, \]–-]',line[m.end():]):
        return 'citation','item '+t
    if p==37 or p==36 and g>=1847:
        need(t in rx.findall(bbl),t)
        return 'bibliography',t
    a,b=ranges[p]
    ids=range(max(1,a-4),min(len(tex),b+4)+1)
    ls=[i for i in ids if t in rx.findall(tex[i-1].replace(r'\readsquare',r'\readsquare{2}'))]
    if ls:return 'source window',','.join(map(str,ls))
    return 'unresolved',line
out=io.StringIO()
writer=csv.writer(out,delimiter='\t',lineterminator='\n')
writer.writerow(('page','line','column','numeric text','classification','evidence'))
g=0
stats=Counter()
for p,page in enumerate(pages,1):
    need(Counter(rx.findall(page))==Counter(rx.findall(' '.join(words[p]))),p)
    need(dig(page)==dig(raw[p-1])==dig(''.join(words[p])),p)
    page_first=g+1
    for j,line in enumerate(page.splitlines(),1):
        g+=1
        for m in rx.finditer(line):
            kind,why=support(p,g,line,m)
            if kind=='unresolved':print(p,j,g,m[0],line)
            writer.writerow((p,j,m.start()+1,m[0],kind,why))
            stats[kind]+=1
print(stats)
need(stats['unresolved']==0)
need(sum(stats.values())==len(rx.findall(layout))==2486)
need(layout.count('↦')==5 and layout.count('⟼')==1 and '7→' not in layout)
need(sum(dig(layout).values())==3575)
for value in ['29 392 896/29 392 896','1 392 056','1 048 576','1 245 184',
              '0.00272','.095439583380','.000001659153','.000000029563',
              '.565161784201','4.37.1','40 of 40','86068','86064','4684']:
    need(value in layout,value)
ledger=Path('edition/numbers.tsv')
need(ledger.read_text()==out.getvalue(),'ledger mismatch')
print(len(pages),'pages,',sum(stats.values()),'layout occurrences,',len(set(rx.findall(layout))),
      'distinct,',sum(dig(layout).values()),'digits,',sum(len(rx.findall(w)) for seq in words.values() for w in seq),'word-level occurrences')
