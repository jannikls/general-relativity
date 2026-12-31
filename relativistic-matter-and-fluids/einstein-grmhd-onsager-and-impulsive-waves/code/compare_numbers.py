"""Reconcile pdftotext -raw tokens with the TeX build and certificate files."""
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path
import math, json, re, sys
getcontext().prec=130
base=Path(__file__).resolve().parent
build=Path(sys.argv[1])
raw=Path(sys.argv[2]).read_text()
src=(build/'manuscript.tex').read_text().split(r'\begin{document}')[1]
aux=(build/'manuscript.aux').read_text()
bbl=(build/'manuscript.bbl').read_text()
waves=json.loads((base/'waves/certificates.json').read_text())
native=(base/'coupling/certificates.txt').read_text()
log=(base/'verification.log').read_text()
def check(x,context):
    if not x: raise ValueError(context)
number=re.compile(r'[0-9]+(?:\.[0-9]+)?')
nums=number.findall
def require_text(s):
    check(s in flat,s)
pages=raw.rstrip('\f\n').split('\f')
clean=[]
for i,p in enumerate(pages,1):
    if i>1:
        no,p=p.split('\n',1)
        check(no==str(i),'page number')
    clean.append(p)
flat='\n'.join(clean)
def ball(s):
    if not s.startswith("["): return D(s),D(s)
    m=re.fullmatch(r'\[([0-9.]+) \+/- ([0-9.e+-]+)\]',s)
    x,r=map(D,m.groups())
    return x-r,x+r
def rounded(pair,n):
    l,r=pair
    a,b=(format(x,'.%df'%n) for x in (l,r))
    check(a==b,'ambiguous rounding')
    return a
def unitinterval(s):
    a,b,e=re.fullmatch(r'\[(\d+),(\d+)\]e-(\d+)',s).groups()
    return D(a).scaleb(-int(e)),D(b).scaleb(-int(e))
values={}
def sign(x):
    return '+' if int(x)>0 else '−'
for name,c in waves.items():
    exact=c['exact']
    a,b,k=re.fullmatch(r'(\d+)\*h2\*\*2 ([+-]\d+)\*h2 ([+-]\d+)',exact['polynomial'].replace('+ ','+').replace('- ','-')).groups()
    poly=a+'H2 '+b.replace('-','−')+'H '+k.replace('-','−')
    value=rounded(ball(c['mass']),6)
    check(value==rounded(ball(c['integral']),6),'shock weight')
    j='∗' if name=='Euler' else str(int(D(c['j'])))
    region=c['left']['region']+c['right']['region']
    line=' '.join((name.capitalize(),j,str(c['m']),str(c['a']),str(c['b']).replace('-','−'),poly,sign(exact['sign']),region,value))
    require_text(line)
    values[value]=name
check('-(5*h2 - 18)*(275*h2**2 + 16450*h2 - 129564)/675'==waves['fast']['exact']['energy'],'factor')
check('−5H−18675(275H2+16450H−129564)' in re.sub(r'\s','',flat),'fast reduction')
check(re.search(r'Lorentz factors exceed 10 and 6',flat),'Lorentz statement')
for k,m in [('fast',10),('slow',6)]: check(ball(waves[k]['left']['u'][0])[0]>m,k)
rows=native.split('shard=')[1:]
check(len(rows)==16,'crossing count')
for i,row in enumerate(rows):
    a=i%8
    w=F(80+a,112)
    d=1/(3*w)
    ratio=d*(1-d*d)/(w*(1-w*w))
    weight=(D(ratio.numerator)/D(ratio.denominator)).ln()
    check(row.startswith(f'{i} w={80+a}/112 L={i//8}/4 lambda={1+a}/32\n'),'data header')
    for key in ['D_matter','DR_integral']:
        interval=unitinterval(re.search(key+'=(.*)',row)[1])
        check(interval[0]<=weight<=interval[1],key)
        value=rounded(interval,13)
        require_text(f'\n{80+a} {1+a} {value}\n')
        values[value]=f'crossing {80+a}/112'
    tidal=unitinterval(re.search(r'tidal_zz=(.*)',row)[1])
    check(tidal[0]<=D(1+a)/16<=tidal[1],'tidal')
    if a==4:
        check((w,d,ratio)==(F(3,4),F(4,9),F(16640,15309)),'ratio')
        for s in ['3/4 and 4/9','λ = 5/32','log(16640/15309)','w = 3/4','d = 4/9']:require_text(s)
        check(flat.count(value)==3 and flat.count('−5/16 and +5/16')==2,'highlight')
    check('abs<1e-96' in row and 'D_geom=0 (analytic)' in row,'residual')
    check(1-F(512+(1+a)**2,4096)==1-(F(1,2)+F(1+a,32)**2)/4,'data bound')
for key,n in [('profile',528),('gaussian',192),('layer_bound',64),('scales',192)]:
    check(len(re.findall('^'+key+' ',native,re.M))==n,key)
for s in ('691 scalar comparisons','88 cumulative','112 cumulative','199 cumulative','221 cumulative',
          '400 bits','108 flux residuals < 1e-100','6 quadrature differences < 1e-88','16/16'):
    check(s in log,s)
for s in ('10−100','10−88','10−96','691 scalar comparisons','221 scalar identities','88 after','112 after','199 after',
          '400 bits','400-bit','all 108','192 power and 192','64 frozen layer bounds and 528 profile','33 sampled'):
    require_text(s)
print('Verified all signed quadratic rows, region pairs and entropy roundings, both field values, highlighted ratios, tidal signs, residual powers and counts.')
# Account for all printed tokens, including indices, citations and layout counters.
labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
cites=dict(re.findall(r'\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
def cite(m):
    items=[cites[k] for k in m[1].split(',')]
    return ' '+' '.join(items if len(items)<3 else [items[0],items[-1]])+' '
bc=flat.index('[1] L. Onsager')
references=flat[bc:]
bibtex=bbl.split(r'\bibitem')[1:]
check(len(bibtex)==len(cites)==44,'references')
for j,(item,printed) in enumerate(zip(bibtex,re.split(r'(?m)^\[\d+\] ',references)[1:]),1):
    key,content=item[1:].split('}',1)
    check(int(cites[key])==j,key)
    content=re.sub(r'\\href\{[^}]*\}','',content)
    check(nums(content)==nums(printed),(key,nums(content),nums(printed)))
check([int(x) for x in re.findall(r'(?m)^\[(\d+)\] ',references)]==list(range(1,45)),'bibliography numbering')
print('Bibliographic number sequences agree with all 44 linked or plain entries.')
def source(s):
    s=re.sub(r'\\rightskip=.*|\\setlength\{\\tabcolsep\}\{.*?pt\}|\\hspace\{\d+mm\}|\\(?:thick|med)muskip=\d+mu','',s)
    s=s.replace(r'\texorpdfstring{$L^1$}{L1}',r'$L^1$')
    s=re.sub(r'\\t?frac(\d)(\d)',r' \1 \2 ',s)
    s=re.sub(r'\\cite\{(.*?)\}',cite,s)
    s=re.sub(r'\\(?:thm|eq)?ref\{(.*?)\}',lambda m:' '+labels[m[1]]+' ',s)
    return s
def eqcount(s):
    total=0
    for m in re.finditer(r'\\begin\{(equation|align)\}(.*?)\\end\{\1\}',s,re.S):
        eq=m[2]
        if m[1]=='equation':total+=1
        else:
            eq=re.sub(r'\\begin\{pmatrix\}.*?\\end\{pmatrix\}','',eq,flags=re.S)
            total+=1+eq.count(r'\\')-eq.count(r'\nonumber')
    return total
sections=['front','I','II','III','IV','V','VI','VII','VIII','IX','X','XI','XII','XIII','XIV','XV','XVI','XVII','XVIII','A']
tex=re.split(r'\\section\{',src)
body=re.split(r'(?m)^(?:[IVX]+\. [A-Z]|Appendix A:)',flat[:bc])
check(len(tex)==len(body)==len(sections),(len(tex),len(body)))
theorems=fig=0
figures=[
 '1 2 1 3 1 3 1 0.5 0 0.5 1 0 30 60 90 0.2 0.3 0.4 0.5 20 10 0 10 20 2',
 '0.08 0.04 0 0.04 0.08 0.5 1 2 5 10 20 50 100',
 '0 0 3 4 4 9 0 0.25 0.5 0.75 1 0 0.05 0.1 0.15 1 0']
bad=[]
for sec,t,p in zip(sections,tex,body):
    counts=Counter(nums(source(t)))
    extra=eqcount(t)
    for k in range(1,extra+1):
        require_text('('+sec+'.'+str(k)+')')
        counts[str(k)]+=1
    for _ in re.finditer(r'\\begin\{(?:theorem|proposition|definition|lemma)\}',t):
        theorems+=1
        counts[str(theorems)]+=1
    if sec=='A':counts.update('1234')
    if r'\includegraphics' in t:
        panel=p.split('(a) ')[1].split('FIG. ')[0]
        check(nums(panel)==figures[fig].split(),('figure',fig+1,nums(panel)))
        counts.update(nums(panel))
        fig+=1
        counts[str(fig)]+=1
    got=Counter(nums(p))
    if got!=counts: bad.append((sec,dict(got-counts),dict(counts-got)))
check(not bad,('section, extra PDF tokens, missing PDF tokens',bad))
check(theorems==12 and fig==3,'counters')
print('TeX and PDF numeric multisets agree separately for front matter, 18 sections and appendix, including all three sets of plot labels.')
print('Page headers, equation sequences, theorem, figure, appendix and citation numbers included.')
print('PASS',len(nums(raw)),'of',len(nums(raw)),'numeric tokens across',len(pages),'pages.')

# Compare vector path vertices in TeX points to the underlying data.
def chart(name):
    return (base/'figures'/(name+'.tex')).read_text()
def paths(name):
    return [re.findall(r'\(([\d.]+),([\d.]+)\)',segment)
        for segment in re.findall(r'plot coordinates \{([^}]*)\}',chart(name))]
def point(pair,x,y,precision):
    err=max(abs(float(pair[0])-x),abs(float(pair[1])-y))
    check(err <= 0.50001*10**(-precision),(pair,x,y))
curves=paths('speeds')
check(len(curves)==10,'sheets')
for j,curve in enumerate(curves):
    check(len(curve)==101,'angular grid')
    right=j>=7
    a=1/3 if right else 1/2
    for i,xy in enumerate(curve):
        t=i/100
        mu=math.cos(math.radians(40*t-20 if right else 90*t))**2
        L=a+1/3-a*(1-mu)/3
        disc=math.sqrt(max(0,L*L-4*a*mu/3))
        fast,slow=(L+disc)/2,(L-disc)/2
        if right:
            val=[fast,a*mu,slow][j-7]
            point(xy,275+172*t,31+330*(val-.15),2)
        else:
            val=[fast,a*mu,slow,0,slow,a*mu,fast][j]
            point(xy,33+172*t,97+(66 if j<4 else -66)*math.sqrt(val),2)
jump=chart('jumps')
markers=re.findall(r'\(([\d.]+),[\d.]+\) circle \(2\.(?:55|65)pt\)',jump)
weights=re.findall(r'\(([\d.]+),[\d.]+\) circle \(2\.7pt\)',jump)
check((len(markers),len(weights))==(10,6),'marker counts')
for i,c in enumerate(waves.values()):
    for j,key in enumerate(('left','right')):
        if i<5:
            state=c[key]
            z=ball(state['normal2'])[0]-ball(state['alfven2'])[0]
            check(abs(D(markers[2*i+j])-173-1000*z)<D('.005'),'signed gap')
    mass=float(ball(c['mass'])[0])
    check(abs(293+155*math.log(2*mass)/math.log(200)-float(weights[i]))<.005,'weight marker')
curve,=paths('crossing')
dots=re.findall(r'\(([\d.]+),([\d.]+)\) circle \(1\.13pt\)',chart('crossing'))
check(len(curve)==129 and dots==curve[::4],'profile markers')
w,d=F(3,4),F(4,9)
for i,xy in enumerate(curve):
    q=F(i,128)
    v=w+q*(d-w)
    profile=(d-w)*3*(1+v*v)*(v-w)*(v-d)/(v*(1-v*v)**2)
    point(xy,float(273+178*q),float(33+900*profile),3)
print('PASS 1010 characteristic vertices, 16 gap and weight positions, 129 layer vertices and 33 sample markers.')
