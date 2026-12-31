"""Check a Poppler -raw text extraction against the paper sources and calculations.
Run with one argument, a directory with raw.txt and the unpacked sources.
"""
import csv, re, sys, subprocess, tempfile
from collections import Counter
from decimal import Decimal as D, getcontext
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
getcontext().prec=140
root=Path(__file__).resolve().parents[1]
src=Path(sys.argv[1]).resolve()
pdf=(src/'raw.txt').read_text().replace('−','-')
tex=(src/'manuscript.tex').read_text()
bbl=(src/'manuscript.bbl').read_text()
part=(root/'evidence/part1.log').read_text()
extra=(root/'evidence/extra.log').read_text()
native=(root/'evidence/x86.log').read_text()
tokens=list(re.finditer(r'\d+(?:\.\d+)?',pdf))
marks={}
def mark(j,label):
    assert j not in marks,(tokens[j],marks.get(j),label)
    marks[j]=label
def mark_span(a,b,label):
    for j,m in enumerate(tokens):
        if a<=m.start() and m.end()<=b:mark(j,label)
def nums(s):return re.findall(r'\d+(?:\.\d+)?',s)
pages=pdf.rstrip('\f').split('\f')
for i,m in enumerate(re.finditer(r'\f(\d+)\n',pdf),2):
    assert int(m[1])==i
    mark_span(*m.span(1),'page')
assert len(marks)==len(pages)-1
# Compare the entire sequence of printed reference numerals in citation order.
ib=pdf.index('[1] Charles R. Evans')
entries=re.split(r'\\bibitem\{[^}]+\}',bbl)[1:]
expected=[]
for i,e in enumerate(entries,1):
    e=re.sub(r'\\href\{[^}]+\}', '', e)
    expected += [str(i)] + nums(e)
found=[m[0] for j,m in enumerate(tokens) if m.start()>=ib and j not in marks]
if expected!=found:
    for j,(a,b) in enumerate(zip(expected,found)):
        if a!=b: print('Reference difference',j,expected[max(0,j-4):j+5],found[max(0,j-4):j+5]);break
    raise ValueError('bibliography numbers')
for j,m in enumerate(tokens):
    if m.start()>=ib and j not in marks:mark(j,'bibliography')
# The compact tables are regenerated directly from both rounded bounds and the numerical records.
with tempfile.TemporaryDirectory() as td:
    subprocess.run([sys.executable,'-B',str(root/'checks/display.py')],cwd=td,check=True)
    for name,count in [('grid0',21),('grid1',21),('matched',10),('frequencies',10)]:
        filename=name+'.tex'
        table=(Path(td)/filename).read_text()
        assert table==(src/filename).read_text()
        rows=re.findall(r'^\$.*',table,re.M)
        assert len(rows)==count
        for row in rows:
            vals=re.findall(r'\$([^$]+)\$',row)
            s=' '.join(vals)
            assert pdf.count(s)==1,s
            a=pdf.index(s)
            for k,t in enumerate(re.finditer(r'\d+(?:\.\d+)?',s)):
                label='mode estimates' if name=='frequencies' else 'radial estimates' if name=='matched' and k==7 else 'response tables'
                mark_span(a+t.start(),a+t.end(),label)
# Check signs, ball radii and reported rounding. The first ten values share a radius.
def balls(line):
    return [(D(a)-D(b),D(a)+D(b)) for a,b in re.findall(r'\[(-?[\d.]+(?:e[+-]?\d+)?) \+/- ([\d.]+(?:e[+-]?\d+)?)\]',line)]
def group(prefix):
    return [balls(l) for l in part.splitlines() if l.startswith(prefix)]
def single(prefix):return group(prefix)[0]
longvals=[*single('image '),*single('lambda '),*single('decaying lambda'),single('node image')[2]]
v=single('visibility image')
longvals.extend([v[3],v[2],v[4]])
stars=[r[0] for k in ['c [','rho_c [','M [','R ['] for r in group(k)]
stars.extend([r[-1] for r in group('Cowling l=2')])
def intervals(row):
    return [(D(a).scaleb(-int(p)),D(b).scaleb(-int(p))) for a,b,p in re.findall(r'\[(\d+),(\d+)\]e-(\d+)',row)]
rows=(root/'response/certificates.txt').read_text().splitlines()
limit=intervals(next(l for l in rows if l.startswith('limit ')))
ivs=[intervals(l)[-5:] for l in rows]
widths=Counter((b-a)*10**42 for v in ivs for a,b in v)
assert len(rows)==53 and widths=={D(1):255,D(2):10}
def signed(m):
    return D(('-' if pdf[m.start()-1]=='-' else '')+m[0])
def check_group(places,boxes):
    got=[(j,m) for j,m in enumerate(tokens) if j not in marks and '.' in m[0] and len(m[0].split('.')[1])==places]
    assert len(got)==len(boxes),(len(got),boxes)
    for (j,m),(a,b) in zip(got,boxes):
        value=signed(m)
        assert value-D(1).scaleb(-places)<=a<=b<=value+D(1).scaleb(-places),(m,a,b)
        if places==35:assert pdf[m.end():].startswith(' 10-35')
        mark(j,'enclosed centres')
check_group(35,longvals)
check_group(30,stars)
check_group(40,limit[1:])
def confirm(label,box,places,repeats=1,radius=None):
    a,b=box
    mid=(a+b)/2
    val=f'{mid:.{places}f}'
    tol=(D('.5') if radius is None else D(radius))*D(1).scaleb(-places)
    assert D(val)-tol<=a<=b<=D(val)+tol,(a,b,val,tol)
    hits=[j for j,m in enumerate(tokens) if j not in marks and m[0]==val.lstrip('-') and signed(m)==D(val)]
    assert len(hits)==repeats,(val,hits,repeats)
    for j in hits:mark(j,label)
for i,k in enumerate([1,1,2,2]):confirm('mass derivatives',group('TOV d ')[i%2][k],6)
ind=group('sonic acoustic index')
for i,dp in [(0,6),(1,5),(3,5)]:confirm('indicial values',ind[i][0],dp)
confirm('node and fold',single('dk/dtheta')[0],10,radius=1)
confirm('node and fold',single('double sonic derivative')[0],11)
confirm('node and fold',single('min curvature')[0],8)
confirm('node and fold',single('min curvature')[1],6)
for i,places in [(1,12),(2,9),(4,9)]:confirm('endpoint rounding',limit[i],places)
for target,count in [(1000,5),(1000,3),(100000,5)]:
    sample=[v for r,v in zip(rows,ivs) if r.startswith('match ') and int(r.split()[2])==target and int(r.split()[1])<=count]
    assert len(sample)==count
    for col in [2,4]:
        ordered=sorted(v[col] for v in sample)
        lo,hi=ordered[0],ordered[-1]
        confirm('range percentages',(100*(hi[0]/lo[1]-1),100*(hi[1]/lo[0]-1)),5,2)
def estimate(x,p): confirm('numerical comparisons',(x,x),p)
for row in extra.splitlines():
    if row.startswith('match ') and 'eig0=' in row:
        x=D(row.split('eig0=')[1].split()[0])
        if x<0 or x<D('.1'):estimate(x,6)
    if row.startswith(('n 2.0 first_peak','n 2.5 first_peak')):estimate(D(row.split()[3]),5)
modes=list(csv.DictReader((root/'response/modes.csv').open()))
for i in [6,9]:
    m=modes[i]
    estimate(100*(1-D(m['f_R_re'])/D(m['cow_R'])),2)
err=D(extra.split('max |delta| ')[1].splitlines()[0])
estimate(err*10**10,2)
assert re.search(r'4\.21\s*×\s*10-10',pdf)
change=max([D(row['max_change']) for row in modes]+[D(native.split('change in this replay ')[1].splitlines()[0])])
assert change<D('2.3e-7') and re.search(r'2\.3\s*×\s*10-7',pdf)
# Figures are counted independently (including subscripts, axes and legends).
for begin,end in [('a Sonic direction','FIG. 1.'),('a Inertia deficit','FIG. 2.'),('a Fluid frequency','FIG. 3.')]:
    a=pdf.index(begin)
    b=pdf.index(end,a)
    name={'FIG. 1.':'directions','FIG. 2.':'matches','FIG. 3.':'waves'}[end]
    assert nums(pdf[a:b])==nums((src/(name+'.txt')).read_text())
    mark_span(a,b,'figure labels')
literature={'0.3558019','1.8896244','0.49','0.0105','0.42','0.20','1.0212'}
settings={'2.81','0.39','0.32','0.46','1.4','1.8','0.7','0.6','1.5','2.5','2.3'}
for j,m in enumerate(tokens):
    if j in marks:continue
    s=m[0]
    if '.' in s:
        if s in literature:mark(j,'literature')
        elif s in settings and s in tex:mark(j,'parameters and comparison bounds')
        else:print('DECIMAL',s,pdf[m.start()-12:m.end()+12])
# Verify every printed equation locator, sequentially numbered within sections.
last={}
for e in re.finditer(r'\(([IVX]+)\.(\d+)\)',pdf[:ib]):
    se,i=e[1],int(e[2])
    if i==last.get(se,0)+1:last[se]=i
    assert 1<=i<=last[se]
    mark_span(*e.span(2),'equation locators')
for c in re.finditer(r'\[\d+(?:[ ,–-]+\d+)*\]',pdf[:ib]):
    if all(1<=int(i)<=len(entries) for i in nums(c[0])):
        mark_span(*c.span(),'citations')
# Reconcile the multiset of all visible body numerals, removing only non-printing commands.
aux=(src/'manuscript.aux').read_text()
labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
body=tex.split(r'\begin{document}')[1]
generated=Counter()
for kind in [r'\\begin\{(?:theorem|lemma|proposition)\}',r'\\begin\{figure\*\}']:
    generated.update(str(j+1) for j in range(len(re.findall(kind,body))))
generated.update(labels[key] for key in re.findall(r'\\ref\{([^}]+)\}',body) if labels[key].isdigit())
body=re.sub(r'\\(?:includegraphics|setlength|rows|pdf[a-z]+|label|ref|eqref|cite|bibliography|bibliographystyle)(?:\[[^\]]+\])?\{[^{}]*\}(?:\{[^{}]*\})?','',body)
body=re.sub(r'\\(?:hspace|vspace)\{[^{}]*\}|\\(?:rightskip|spaceskip)=[^\n]*','',body)
body=re.sub(r'\\(?:begin|end)\{tabular\}\{[^}]+\}', '',body)
body=body.replace(r'\frac12',r'\frac{1}{2}').replace(r'\tfrac12',r'\tfrac{1}{2}')
nonbody={'page','equation locators','citations','bibliography','figure labels','response tables','radial estimates','mode estimates'}
actual=Counter(m[0] for j,m in enumerate(tokens) if marks.get(j) not in nonbody)
target=Counter(nums(body))+generated
assert actual==target,(actual-target,target-actual)
# Check labels of all displayed equations and every cross-reference to them.
observed=Counter(re.findall(r'\(([IVX]+\.\d+)\)',pdf[:ib]))
expected=Counter(sec+'.'+str(n) for sec,k in last.items() for n in range(1,k+1))
expected.update(labels[key] for key in re.findall(r'\\eqref\{([^}]+)\}',tex))
assert observed==expected,(observed-expected,expected-observed)
assert pdf.count('↦')==body.count(r'\maps')
assert '7→' not in pdf
for j,m in enumerate(tokens):
    if j not in marks:
        assert m[0].isdigit(),m
        mark(j,'symbolic constants, counts and parameters')
print('Source multiset including derived counters agrees. Equation references verified.')
print('Coverage',len(marks),len(tokens),dict(Counter(marks.values())))
assert len(marks)==len(tokens)
assert sum(1 for _ in re.finditer(r'10-42',pdf))>=2
print('PASS extracted numbers, 53 response rows, 265 widths, 10 mode rows and all fixed-target ranges')
