"""Reconcile the printed numbers with the build and the numerical records."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
from pathlib import Path
from collections import Counter
import re,sys
from difflib import SequenceMatcher
base=Path(sys.argv[1] if len(sys.argv)>1 else '.')
def read(f):return Path(f).read_text()
raw=read(base/'raw')
tex=read(base/'manuscript.tex').split(r'\begin{document}')[1]
aux=read(base/'manuscript.aux')
bbl=read(base/'manuscript.bbl')
num=lambda s:re.findall(r'[0-9]+(?:\.[0-9]+)*',s)
labels=dict(re.findall(r'\\newlabel{([^}]+)}{{([^}]+)}',aux))
bib=dict(re.findall(r'\\bibcite{([^}]+)}{{([0-9]+)}',aux))
total=0
def check(label,got,want):
    global total
    if got!=want:
        print(label, 'unexpected',Counter(got)-Counter(want),'missing',Counter(want)-Counter(got))
        n=0
        for tag,i,j,k,l in SequenceMatcher(None,got,want,autojunk=False).get_opcodes():
            if tag!='equal':
                print('change',i,got[i:j],'vs',k,want[k:l], 'context',got[max(0,i-5):i],got[j:j+4])
                n+=1
                if n>15:break
        raise AssertionError(label)
    print(label,len(got),'matched')
    total+=len(got)
pages=raw.rstrip('\f').split('\f')
check('page numbers',[p.splitlines()[0] for p in pages[1:]],[str(i+1) for i in range(1,len(pages))])
pdf=pages[0]+'\n'+'\n'.join(p.split('\n',1)[1] for p in pages[1:])
pos=pdf.index('[1] P. Pani,')
body,refs=pdf[:pos],pdf[pos:]
reftext=re.sub(r'\\href{[^}]*}', '', bbl.split('{99}')[1])
reftext=re.sub(r'\\bibitem{([^}]*)}',lambda m:' '+bib[m[1]]+' ',reftext)
check('bibliography',num(refs),num(reftext))
assert len(bib)==56
def normalize(x):
    def citation(m):
        ids=sorted(int(bib[k]) for k in m[1].split(','))
        if len(ids)>2 and ids[-1]-ids[0]==len(ids)-1:ids=[ids[0],ids[-1]]
        return ' '+' '.join(map(str,ids))+' '
    x=re.sub(r'\\cite{([^}]+)}',citation,x)
    x=re.sub(r'\\label{[^}]*}', ' ',x)
    x=re.sub(r'\\(?:eq)?ref{([^}]+)}',lambda m:' '+labels[m[1]]+' ',x)
    x=x.replace(r'\bnd',' 81/37120 ').replace(r'\kE',' 2 ').replace(r'\half',' 1/2 ')
    x=re.sub(r'\\tfrac(\d)(\d)',r'\1/\2',x)
    x=re.sub(r'\[[-.\d]+(?:pt|em)\]', ' ',x)
    x=re.sub(r'\\hspace{\d+pt}',' ',x)
    x=x.replace(r'\sph',' 2 ').replace('s_5^2','s^2_5')
    # The PDF emits raised limits before lowered ones in these two settings.
    x=x.replace(r'\sum_{k=0}^{n-1}',r'\sum^{n-1}_{k=0}')
    return x
def segment(start,end):
    global body
    a=body.index(start)
    b=body.index(end,a)+len(end)
    part=body[a:b]
    body=body[:a]+'\n'+body[b:]
    return part
floats={}
for k,start,end in [
('cap','(a) Killing','analytic at the cap.'),
('magnetic','(a) Kww','the subtracted entries.'),
('fluid','(a) Barrier','right are interior values.'),
('modes','TABLE I.','−4q)/L'),
('points','TABLE II.','1.829603'),
('grid','TABLE III.','89–90 40 1250 1,1,1'),
('formal','TABLE IV.','and the resonant logarithm'),
('tests','TABLE V.','Corrupted transcripts 12/12')]:
    floats[k]=segment(start,end)
def take(m):
    kind=m[1]
    src=m[2]
    label=re.search(r'\\label{([^}]+)}',src)[1]
    src=normalize(src)
    if kind.startswith('figure'):
        name=re.search(r'figures/([a-z]+).pdf',src)[1]
        nodes=re.findall(r'\\node[^;]*? at \([0-9.,]+\) \{(.*?)\};',read('figures/'+name+'.tex'))
        want=num(' '.join(nodes))+[labels[label]]+num(src)
    else:
        name=label
        src=re.sub(r'\\begin{tabular.*|\\cmidrule.*','',src)
        src=re.sub(r'\\multicolumn{\d+}', '',src)
        want=num(src)
    check(name,num(floats[name]),want)
    return '\n'
tex=re.sub(r'\\begin{(table\*?|figure\*?)}(.*?)\\end{\1}',take,tex,flags=re.S)
seq=iter(range(1,11))
tex=re.sub(r'\\begin{(theorem|proposition|lemma|definition)}',lambda m:' '+str(next(seq))+' ',tex)
tex=normalize(tex)
sections='I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI XVII XVIII'.split()
expected=[]
for sec,chunk in zip(sections,tex.split(r'\section{')[1:],strict=True):
    k=0
    for m in re.finditer(r'\\begin{(equation|align|gather)}(.*?)\\end{\1}',chunk,re.S):
        lines=[m[2]] if m[1]=='equation' else re.sub(r'\\begin{pmatrix}.*?\\end{pmatrix}', '',m[2],flags=re.S).split(r'\\')
        k+=sum(r'\nonumber' not in l for l in lines)
    expected += [f'{sec}.{i}' for i in range(1,k+1)]
tag=r'\(([IVX]+\.\d+)\)'
# Equation references also have parentheses in print. Compare all occurrences.
refs2=re.findall(r'(?<![A-Z])([IVX]+\.\d+)',tex)
tags=re.findall(tag,body)
assert Counter(expected+refs2)==Counter(tags),(Counter(expected+refs2)-Counter(tags),Counter(tags)-Counter(expected+refs2))
check('display labels and references',sorted(tags),sorted(expected+refs2))
body=re.sub(tag,' ',body)
tex=re.sub(r'(?<![A-Z])([IVX]+\.\d+)',' ',tex)
check('body',num(body),num(tex))
assert total==len(num(raw))
print('occurrences',total)

# Quantitative checks use the recorded balls, not binary floating point.
import sympy as sp
from flint import arb,ctx
ctx.prec=600
ctx.threads=1
def log(name):return read('logs/'+name+'.log')
def rounded(ball,digits):
    return abs(ball-arb(digits))<arb(1)/(2*10**len(digits.split('.')[1]))
answers=re.findall(r'^(\d+\.\d+) (\d+\.\d+) (\d+\.\d+)$',floats['points'],re.M)
assert len(answers)==5
independent=dict(re.findall(r'^(\d+) (\[.*?\])$',log('continuous'),re.M))
igs=re.findall(r'^certified (\d+) (\d+) n (\d+) N (\d+) orientation -1 .*? \[(\d+), (\d+), (\d+)\]',log('continuous'),re.M)
assert len(igs)==11 and sum(int(i[2]) for i in igs)==480
assert 'PASS independent cover, nodes 480' in log('continuous')
assert re.search(r'0\.17 <\s*Kww\(b\)\s*b5σ2\s*< 0\.28',raw)
assert '∈ [0.01,0.90]' in raw
stresses=re.findall(r'^cluster component l1 (\d+/\d+)',log('independent'),re.M)
assert len(stresses)==3 and all(x in log('matter') and x.replace('/','') in re.sub(r'\s','',raw) for x in stresses)
assert all(sp.Rational(x)<2000 for x in stresses)
assert sp.Rational(6,10)-sp.Rational(2000,10000)>=sp.Rational('.4')
assert sp.Rational(6,160)+sp.Rational(2000,10000)<=sp.Rational('.2375')
theory=read('Certificate.lean')
for ratio in ('81/3712','81/37120','27/18560'):
    assert ratio in theory and ratio.replace('/','') in re.sub(r'\s','',raw)
assert rounded(arb(81)/37120*(arb(354)/1000)**5*10**5,'1.2130909463')
assert '1.2130909463' in raw and '2.186' in raw and '0.018' in raw
assert '1.21309094631181' in log('cross')
brackets={}
for k,l,h in re.findall(r'^(scalar|vortex) ([-.\d]+) ([-.\d]+) surface signs',log('cross'),re.M):
    assert l.replace('-','−') in raw and h.replace('-','−') in raw
    brackets[k]=(arb(l),arb(h))
assert len(brackets)==2
a=brackets['scalar'][1]/10
assert a<arb('.142') and a+(1+a)*(1+3*a)/16<arb('.245') and a>arb(1)/16
q=arb('.7').sqrt()
assert (1-q)/(3*q-1)<arb('.11')
for host in 'ABC':
    for bits in (256,512):
        flux=log(f'{host}-{bits}')
        roots=log(f'{host}-roots-{bits}')
        assert f'{host} cover {bits} identical' in log('replay')
        assert f'{host} roots {bits} identical' in log('replay')
        points={k:(arb(y),arb(z)) for k,y,z in re.findall(r'point (\d+) /100 K (\[.*?\]) ln\(mu\*/b\) (\[.*?\])',flux)}
        assert len(points)==len(independent)==12
        for k,(y,z) in points.items():
            w=arb(independent[k])
            assert w.overlaps(y) and z.overlaps(20*w/(3*(arb(k)/100)**2))
        for t,y,z in answers:
            k=str(int(t.split('.')[1]))
            Y,Z=points[k]
            assert rounded(Y,y) and rounded(Z,z)
            assert rounded(arb(independent[k]),y) and rounded(20*arb(independent[k])/(3*arb(t)**2),z)
        tiles=re.findall(r'^tile (\d+) (\d+) /100 nodes (\d+) N (\d+) pieces (\d+) K/s\^2 bounds (\[.*?\]) (\[.*?\]) OK$',flux,re.M)
        assert len(tiles)==11 and sum(int(i[2]) for i in tiles)==552 and sum(int(i[4]) for i in tiles)==712
        rows=[num(line) for line in floats['grid'].splitlines() if re.match(r'\d+–',line)]
        assert len(rows)==11
        for row,F,G in zip(rows,tiles,igs):
            assert row==list(F[:5]+G)
            assert arb('.17')<arb(F[5])<arb(F[6])<arb('.28')
        for k,(lo,hi) in brackets.items():
            x,y,l,r=map(arb,re.findall(r'\[.*?\]',next(line for line in roots.splitlines() if line.startswith(k))))
            assert lo<x<y<hi and (r<0<l if k=='scalar' else l<0<r)
print('six covers, 22 grid rows, five pairs of rounded values, two signed roots, fluid constants and stress margins verified')
# Parse the coefficient lists from the printed page in increasing powers of t.
t=sp.Symbol('t')
pol=lambda a:sum(int(c)*t**i for i,c in enumerate(a.split(',')))
def lists(x):return [pol(a) for a in re.findall(r'\[([0-9,]+)\]',x)]
part=re.sub(r'\(VII\.\d+\)|\s','',raw)
part=part.split('Forthethirddegreetheentriesare')[1].split('Theselistsspecify')[0]
rows=re.split(r'(\d+)([ABD])([345])=',part)
assert len(rows)==37
terms={}
for i in range(1,len(rows),4):
    den,k,n,term=rows[i:i+4]
    factors=lists(term)
    if k=='B':
        assert len(factors)==2
        value=factors[0]*factors[1]
    else:
        powers=[0]+[int(x) for x in re.findall(r'\+t(\d+)\[',term)]
        assert len(powers)==len(factors)
        value=sum(p*t**j for p,j in zip(factors,powers))
        if term.startswith('2['):value*=2
    terms[k,int(n)]=value/int(den)
compact=re.sub(r'\s','',raw)
assert 'β2=−' in compact and '3b3s220b2s(2b+3s)603b3s2(2b+3s)10b2s(4b2+24bs+9s2)30' in compact
assert '−320b3s2' in compact
dettext=compact.split('d2=3/50,d3=')[1].split('Thedeterminants')[0]
L=lists(dettext)
assert len(L)==4
assert re.search(r'^8\[.*?\]218375',dettext) and re.search(r'd4=5\[.*?\]214002632',dettext)
assert 'd5=16454546560' in dettext and '+t4[6139' in dettext
det=[sp.Rational(3,50),8*L[0]**2/18375,5*L[1]**2/14002632,(L[2]+t**4*L[3])**2/6454546560]
for ell in range(2,6):
    lines=log('running').split(f'ell {ell} beta\n')[1].splitlines()
    def entry(s):
        assert re.fullmatch(r'[s b0-9+*/()\-]+',s)
        return sp.sympify(s,locals={'s':t,'b':sp.Integer(1)})
    mat=sp.Matrix([[entry(s) for s in row.split('|')] for row in lines[:2]])
    if ell==2:
        tab=sp.Matrix([[-3*t**2/20,-t*(2+3*t)/60],[-3*t**2*(2+3*t)/10,-t*(4+24*t+9*t**2)/30]])
    else:
        a,c,d=[terms[k,ell] for k in 'ABD']
        tab=-sp.Matrix([[t**2*a,t*c],[3*ell*(ell+1)*t**2*c,t*d]])
    assert all(sp.cancel(x)==0 for x in mat-tab)
    assert sp.cancel(mat.det()-t**4*det[ell-2])==0
    assert sp.cancel(mat.det()-entry(lines[2][4:]))==0
    assert 'all four coefficients, determinant and weighted signs OK '+str(ell) in log('independent')
print('16 running entries and four determinants agree as polynomials with the symbolic records')
names=re.findall(r'^theorem (\w+)',theory+'\n'+read('Resonance.lean'),re.M)
assert len(names)==len(set(names))==80
assert names==re.findall(r"^'Tides\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",log('lean'),re.M)
cuts=[names.index(x) for x in ['coeff_start','speed','resonance_factor','buchdahl_algebra','mag_irrot','unique_step']]+[80]
assert [str(y-x) for x,y in zip(cuts,cuts[1:])]==num(floats['formal'])[1:]
assert '4.37.1' in log('lean') and '4.37.1' in raw
assert log('mutations').count('REJECT ')==21 and log('jet_mutations').count('EXTRA REJECT ')==4
u,v=log('negative_tests').split('beta reject')
assert u.count(' reject\n')==12 and v.count(' reject\n')+1+v.count('live tile rejection')==11
assert num(floats['tests'])==[str(x) for x in (80,25,6,480,11,12) for _ in range(2)]
print('Lean names, groups, standard axioms and rejection counts verified')
print(f'PASS {total}/{len(num(raw))} PDF numeric tokens')
