"""Reconcile printed digits with source, figure labels and generated counters.
Run with the released PDF and an unpacked arXiv directory, in that order.
Writes an occurrence ledger on stdout. Requires Poppler pdftotext."""
if not __debug__: raise RuntimeError("Run with assertions enabled")
import re,sys,subprocess,csv
from pathlib import Path
from collections import Counter,defaultdict
pdf=Path(sys.argv[1])
src=Path(sys.argv[2])
def extract(f,layout=True):
    return subprocess.check_output(['pdftotext',*(['-layout'] if layout else []),str(f),'-']).decode()
rx=re.compile(r'[0-9]+(?:\.[0-9]+)?')
def values(s):return Counter(rx.findall(s))
tex=(src/'manuscript.tex').read_text()
bib=(src/'manuscript.bbl').read_text()
bibkeys=re.findall(r'\\bibitem\{(.*?)\}',bib)
assert len(bibkeys)==len(set(bibkeys))==28
papers=re.split(r'\\bibitem\{.*?\}',bib)[1:]
paper_tokens={j:values(re.sub(r'\\href\{.*?\}','',item)) for j,item in enumerate(papers,1)}
sections='I II III IV V VI VII VIII IX X XI XII'.split()
labels={'th:real':1,'th:band':2,'th:ep':3,'lem:tail':4,'prop:order':5,'lem:extrema':6,
        'fig:freq':1,'fig:factors':2,'fig:land':3}
# Resolve section equation counters from each numbered display, including align rows.
ref={}
eq_src=Counter()
expected=defaultdict(Counter)
start=tex.index(r'\begin{document}')
s=tex[start:]
bodies=re.split(r'\\section\{.*?\}',s)
assert len(bodies)==13
bodies[1]=bodies[0]+bodies[1]
for sec,body in zip(sections,bodies[1:]):
    k=0
    for m in re.finditer(r'\\begin\{(equation|align)\}(.*?)\\end\{\1\}',body,re.S):
        for row in m[2].split('\\\\'):
            if r'\nonumber' in row:continue
            k+=1
            id_=sec+'.'+str(k)
            eq_src[id_]+=1
            for key in re.findall(r'\\label\{(.*?)\}',row):
                ref[key]=id_
for key in re.findall(r'\\eqref\{(.*?)\}',s):eq_src[ref[key]]+=1
theory=Counter(str(i) for i in labels.values())
for key in re.findall(r'\\ref\{(.*?)\}',s):
    if key in labels:theory[str(labels[key])]+=1
cites=Counter()
for keys in re.findall(r'\\cite\{(.*?)\}',s):
    ids=sorted(bibkeys.index(k)+1 for k in keys.split(','))
    assert len(ids)<3 or ids==list(range(min(ids),max(ids)+1)),(ids, keys)
    cites.update(str(i) for i in (ids if len(ids)<3 else [ids[0],ids[-1]]))
sec='I'
for lineno,line in enumerate(tex.splitlines(),1):
    if lineno<tex[:start].count('\n')+1:continue
    if line.startswith(r'\section{'):sec=sections[sum(x.startswith(r'\section{') for x in tex.splitlines()[:lineno])-1]
    if line.startswith(r'\begin{tabular*}'):continue # layout width
    for t in rx.findall(line):
        expected[sec][t]+=1
figs={4:'frequencies',19:'factors',22:'landmarks'}
figtokens={p:values(extract(src/('figures/'+name+'.pdf'))) for p,name in figs.items()}
pages=extract(pdf).split('\f')
plain=extract(pdf,False).split('\f')
assert len(pages)==len(plain)==30 and not pages[-1].strip()
bysection=defaultdict(Counter)
eq=Counter()
auto=Counter()
refs=Counter()
ink=defaultdict(Counter)
plot=defaultdict(Counter)
ledger=[]
sec='I'
bibnum=0
checks={
'I':'scope, window and main bounds / cover.py, rectangle.py, band.py, points.py',
'II':'equation parameters and indices / algebra.py, symbolic.py, core.py',
'III':'recurrence, analytic tail and disk bounds / core.py, models.py, second_panels.py',
'IV':'outgoing sector and zero order / manuscript Sec. IV, evidence/panels.log',
'V':'chart, attachment and coverage / models.py, chain.py, cover.py, evidence/panels.log',
'VI':'determinant and winding / rectangle.py, evidence/replay.log, evidence/rectangle.log',
'VII':'flux and convention conversions / symbolic.py, evidence/compare.log, evidence/benchmarks.log',
'VIII':'root and integration estimates / points.py, scatter.py, samples.py',
'IX':'logarithm and interpolation / band.py, second_continuous.py, evidence/continuous.log',
'X':'coalescence, attachment and series / points.py, bridge.py, evidence/bridge.log, algebra.py',
'XI':'subdivision, shooting controls and arithmetic / evidence, requirements.txt, check_bounds.py',
'XII':'conclusion and disclosure'}
def within(i,pat,line):
    return any(m.start()<=i<m.end() for m in re.finditer(pat,line))
for p,page in enumerate(pages[:-1],1):
    assert values(page)==values(plain[p-1]),p
    drawing=p in figs
    for j,line in enumerate(page.splitlines(),1):
        m=re.match(r'\s*([IVX]+)\.\s+[A-Z]',line)
        if m:sec=m[1]
        if 'FIG. ' in line:drawing=False
        if p>=28 and (m:=re.match(r'\s*\[([0-9]+)\]',line)):
            assert int(m[1])==bibnum+1
            bibnum+=1
        for match in rx.finditer(line):
            t=match[0]
            i=match.start()
            if p>1 and j==1:
                assert t==str(p) and line.strip()==t
                basis='page number'
            elif drawing:
                plot[p][t]+=1
                basis='figure scale or label / figures/'+figs[p]+'.pdf, figures.py'
            elif bibnum:
                if within(i,r'^\s*\[\d+\]',line):basis='citation order / '+bibkeys[bibnum-1]
                else:
                    ink[bibnum][t]+=1
                    basis='publication metadata / manuscript.bbl, '+bibkeys[bibnum-1]
            elif m:=re.search(r'\(([IVX]+\.)$',line[:i]):
                k=m[1]+t
                eq[k]+=1
                basis='equation counter or reference / '+k
            elif within(i,r'\[[1-9]\d*(?:(?:, |–)[1-9]\d*)*\]',line):
                refs[t]+=1
                basis='citation / '+bibkeys[int(t)-1]
            elif re.search(r'(?:Theorems?|Proposition|Lemma|Figure|Fig\.|FIG\.)\s*$',line[:i]) or (p==3 and line.startswith('and 3 concern') and i==4):
                auto[t]+=1
                basis='numbered result, figure or cross-reference / manuscript.tex'
            else:
                bysection[sec][t]+=1
                basis=checks[sec]
                if sec=='I' and t in ('2026','30'):basis='manuscript date'
                elif sec=='I' and t in ('3.74','3.75','7.60249','0.74225'):basis='rounded point / excitation.csv at 900000'
                elif t in ('0.066674','0.896911','0.9999'):basis='comparison with published scan / references.bib, wu or lo'
                elif sec=='VIII' and p==19:basis='sample and band scale / excitation.csv, bandnodes.csv'
                elif sec=='XI' and p==26:basis='subcell bounds or numerical validation / evidence/continuous.log, evidence/pointcheck.log, independent.py'
                elif sec=='I' and t in ('0.897667354711373','0.008630636534127','0.552886492130957','0.756132082273570'):basis='double point / ep.csv and points.py'
                basis+=' / Sec. '+sec
            ledger.append((p,j,i+1,t,basis,' '.join(line.split())))
def same(tag,a,b):
    if a!=b:raise ValueError((tag,'extra printed',a-b,'missing in print',b-a))
for ss in sections:same(ss,bysection[ss],expected[ss])
same('equations',eq,eq_src)
same('theorems and figures',auto,theory)
same('citations',refs,cites)
for k,x in paper_tokens.items():same('reference '+str(k),ink[k],x)
for k,x in figtokens.items():same('figure '+str(k),plot[k],x)
assert bibnum==28 and len(ledger)==sum(sum(values(s).values()) for s in pages)
writer=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
writer.writerow(('page','line','column','token','basis','extracted context'))
writer.writerows(ledger)
print(len(ledger),'of',len(ledger),'numeric occurrences reconciled',file=sys.stderr)
