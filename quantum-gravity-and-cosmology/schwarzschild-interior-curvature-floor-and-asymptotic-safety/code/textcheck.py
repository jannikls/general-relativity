"""Compare every printed digit with the article source in reading order.
Run in the data directory. Arguments are a Poppler -raw text file and a
directory with the typeset source, .aux and bibliography."""
import sys,re,collections,hashlib,json
from pathlib import Path
from fractions import Fraction as Q
C=collections.Counter
assert __debug__
extract=Path(sys.argv[1]).read_text()
base=Path(sys.argv[2])
tex=(base/'manuscript.tex').read_text().split(r'\begin{document}')[1]
aux=(base/'manuscript.aux').read_text()
bib=(base/'references.bib').read_text()
bbl=(base/'manuscript.bbl').read_text()
labels=dict(re.findall(r'\\newlabel{([^}]+)}{{([^}]*)}',aux))
cites=dict(re.findall(r'\\bibcite{([^}]+)}{{(\d+)}',aux))
def digits(t):return re.sub(r'\D','',t)
def cite(m):
    n=[cites[v] for v in m[1].split(',')]
    if len(n)==3:
        assert n==['1','2','3']
        n=[n[0],n[-1]]
    return ','.join(n)
def normalize(t):
    t=re.sub(r'\\label{.*?}|\\hspace{[^}]+}|\[[-\d]+pt\]|\.\d+\\textwidth','',t)
    t=re.sub(r'\\cite{(.*?)}',cite,t)
    t=re.sub(r'\\(?:ref|eqref|eqn|secn){(.*?)}',lambda m:labels[m[1]],t)
    t=re.sub(r'\b[IVX]+\.\d+\b','',t)
    t=t.replace(r'\half','12')
    # TeX ships the superscript before the subscript at a common nucleus.
    t=re.sub(r'_(\d)\^(\d)',r'^\2_\1',t)
    return digits(t)
nums=re.findall(r'[0-9]+(?:\.[0-9]+)*',extract)
pages=extract.rstrip('\n\f').split('\f')
assert len(pages)==int(re.search(r'\\newlabel{LastPage}{{}{(\d+)}',aux)[1])
for i in range(1,len(pages)):
    head,pages[i]=pages[i].split('\n',1)
    assert head==str(i+1)
flat='\n'.join(pages)
body,biblio=flat.split('[1] Emilio Elizalde',1)
biblio='[1] Emilio Elizalde'+biblio
# The .bib carries literal author, title and publication fields.
entries=dict(re.findall(r'@misc{(\w+),\s*(.*?)\s*}(?=\s*@|\s*$)',bib,re.S))
expect=''
assert len(entries)==len(cites)==46
for i,k in enumerate(re.findall(r'\\bibitem{(\w+)}',bbl),1):
    assert i==int(cites[k])
    expect+=str(i)+digits(re.sub(r'url=\{[^}]*\}','',entries[k]))
assert expect==digits(biblio)
labels_used=re.findall(r'\\(?:eqref|eqn|ref){([^}]+)}',tex)
refs=C(labels[x] for x in labels_used if re.fullmatch(r'[IVX]+\.\d+',labels[x]))
tags=C(re.findall(r'\(([IVX]+\.\d+)\)',body))
sections='I II III IV V VI VII VIII IX X XI XII XIII XIV XV'.split()
for key,part in zip(sections,tex.split(r'\section{')[1:]):
    n=0
    for m in re.finditer(r'\\begin{(equation|align)}(.*?)\\end{\1}',part,re.S):
        n+=1 if m[1]=='equation' else 1+re.sub(r'\\begin{(pmatrix|cases)}.*?\\end{\1}','',m[2],flags=re.S).count(r'\\')-m[2].count(r'\nonumber')
    for j in range(1,n+1):refs[key+'.'+str(j)]+=1
assert refs==tags,(refs-tags,tags-refs)
body=re.sub(r'\([IVX]+\.\d+\)','',body)
axis=['0.4 0.6 0.8 1 -0.5 0 1 2 (1,2) 0 0 0.25 0.5 0.75 1 1.25 0 0.5 1 2 0',
      '0 0.2 0.4 0.6 0.8 1 0 0.5 1 1.5 0.8 0.85 0.9 0.95 1 -0.3 0 0.3 0 0.8 1.2',
      '0 0.25 0.5 0.75 1 -4 -2 0 2 256 18 13 132 10 3 1 2 -25.5 -25 -24.5 -24 -0.5 0 0.5 10 3 1 1 2']
actual=digits(body)
nt=C()
def relocate(m):
    global actual
    kind,t=m.groups()
    t=re.sub(r'\\includegraphics.*','',t)
    nt[kind]+=1
    i=nt[kind]
    expected=normalize(t)
    if kind=='figure':expected=digits(axis[i-1])+str(i)+expected
    assert actual.count(expected)==1,(kind,i,expected)
    actual=actual.replace(expected,'',1)
    return ''
tex=re.sub(r'\\begin{(table|figure)\*?}(.*?)\\end{\1\*?}',relocate,tex,flags=re.S)
def theorem(m):
    nt[m[1]]+=1
    return str(nt[m[1]])
tex=re.sub(r'\\begin{(theorem|proposition|lemma|corollary)}',theorem,tex)
expect=normalize(tex)
if actual!=expect:
    import difflib
    for action,i,j,k,l in difflib.SequenceMatcher(None,expect,actual,autojunk=False).get_opcodes():
        if action!='equal':print(i,k,expect[i-10:i],'['+expect[i:j]+']','['+actual[k:l]+']',expect[j:j+10])
    raise ValueError('printed digits differ')
print('Source comparison passed',len(nums),'tokens',len(digits(extract)),'digits',len(pages),'pages',sum(tags.values()),'equation labels and calls',nt)

# Numerical assertions in printed order. Prefixes use directed bounds.
cert=Path('certificates')
tokens=re.findall(r'−?[0-9]+(?:\.[0-9]+)+',body.replace('− ','−'))
i=0
def take():
    global i
    result=tokens[i].replace('−','-')
    i+=1
    return result
def literal(s):
    for x in s.split():
        seen=take()
        assert seen==x,(seen,x,i)
data=collections.defaultdict(list)
for f in cert.glob('*.tsv'):
    unit=f.name.split('.')[0]
    for line in f.read_text().splitlines():
        name,a,b,e,_=line.split('\t')
        data[unit,name].append((int(a)*Q(2)**int(e),int(b)*Q(2)**int(e)))
assert len(data)==358 and all(len(v)==12 for v in data.values())
def bounds(name):
    unit,k=name.split(':') if ':' in name else ('verify',name)
    rows=data[unit,k]
    return min(a for a,b in rows),max(b for a,b in rows)
tested=[]
def match(name,interval=None,mode='round',scale=1):
    z=take()
    x=Q(z)*scale
    unit=Q(1,10**len(z.split('.')[1]))*scale
    a,b=bounds(name) if interval is None else interval
    if mode=='round':lo,hi=x-unit/2,x+unit/2
    elif mode=='prefix':lo,hi=(x,x+unit) if x>0 else (x-unit,x)
    assert lo<a<=b<hi,(name,z,float(a),float(b),i)
    tested.append((name,z))
def prefix(name):match(name,mode='prefix')
prefix('Kmin')
for n in [1,2]:match(f'horizon:S{n}.rho')
for name in ['Kmin','Kboost','Rmin']:prefix(name)
literal('2.36')
for n in [1,2]:
    for k in ['rho','S_unit','dS_dw_unit','m2']:match(f'horizon:S{n}.{k}')
literal('0.4 0.6 0.8 -0.5 0.25 0.5 0.75 1.25 0.5')
# Bound log(101/99) with the atanh series and a geometric tail.
# Rational bisection and positive Taylor series with geometric tails.
def root(x,n):
    lo,hi=Q(0),max(Q(1),x)
    for _ in range(180):
        mid=(lo+hi)/2
        if mid**n<x:lo=mid
        else:hi=mid
    return lo,hi
def exp_small(x):
    assert 0<x<1
    y=z=Q(1)
    for j in range(1,26):
        z=z*x/j
        y+=z
    return y,y+z*x/26/(1-x/27)
r=Q(1,100)
t=sum(2*r**(2*j+1)/(2*j+1) for j in range(12))
v=t+2*r**25/25/(1-r*r)
el,eh=root(t/3,2)[0],root(v/3,2)[1]
outer=exp_small(el)[0],exp_small(eh)[1]
match('annular reach',outer)
a,b=bounds('Rmin')
c,d=root(1-r,3)
match('annular radius',(a*c/outer[1]**2,b*d/outer[0]**2))
match('RSch')
literal('4.4 4.5 24.9 -27.6 12.3 -13.5 3.20 3.21 3.25')
for k in ['CH.C','CH.D','delayCap']:match(k)
prefix('unitResponse')
a,b=bounds('unitResponse')
match('square of crossing',(a*a,b*b),'prefix')
match('possible onset',(root(48/b**2,6)[0],root(48/a**2,6)[1]))
literal('5.8.1')
for k in ('u','f','lambda','lambda','f'):match('coexist.'+k)
literal('0.2 0.4 0.6 0.8 0.5 1.5 0.8 0.85 0.9 0.95 -0.3 0.3 0.8 1.2')
for m in [4,1024]:
    for tag in ['FL','BR']:
        for k in ['x','Tnorm','law']:
            scale=Q(1,10**(7 if tag=='FL' else 6)) if m==1024 and k=='law' else 1
            match(f'{tag}.{m}.{k}',scale=scale)
    prefix(f'P.{m}.logDeficit')
    for k in ['x','Tnorm']:
        a,b=bounds(f'P.{m}.{k}')
        assert Q('0.999999995')<a<=b<Q('1.000000005')
assert '2.38419 ×10−7' in body and '1.31130 ×10−6' in body
literal('3.2')
for k in ['g','lambda','EH_R','phi2','tadpole']:
    for n in [1,2]:match(f'S{n}.{k}')
literal('0.08')
inputs=json.loads(Path('data/charts.json').read_text())
for name,r in [('origin_phi_slope_35dp',Q('5e-36')),('h_t_at_18_over_13_centers',Q(2)**-184)]:
    for j in range(2):
        for row in inputs[name]:
            x=Q(row[j])
            match(name,(x-r,x+r))
literal('8.17 5.7 5.9')
for k in ['S_dS','S_Nariai','w_zero_unit','w_critical']:
    for n in [1,2]:match(f'horizon:S{n}.{k}')
for k in ['tau','U','Rcore_div_R']:prefix(k)
literal('1.001 2.001 1.1')
b0=Q(take()+re.search(r'361\.[0-9]{20}\s+(\d{18})',body)[1])
a,b=bounds('Kmin')
assert b0<a<=b<b0+Q('1e-38')
literal('0.08')
for j in (32,96,128,132,133,160,250):
    for n in [1,2]:match(f'horizon:S{n}.{j}.trace')
for n in [1,2]:
    for k in ['t','qroot']:match(f'horizon:S{n}.{k}')
literal('0.25 0.5 0.75 -25.5 -24.5 -0.5 0.5 0.199 2.36 4.37.1')
assert len(tokens)==i
roots=(cert/'roots.log').read_text()
widths=[Q(b)-Q(a) for a,b in re.findall(r' rho \[([^,]+),([^\]]+)\]',roots)]
assert len(widths)==2 and max(widths)<Q('2.36e-24')
rates=re.findall(r'worst contraction ([0-9.]+)',roots)
assert len(rates)==6 and max(map(Q,rates))<Q('0.199')
assert roots.count('steps 95 degrees 37 positive/decreasing/negative [44, 19, 32]')==2
for k in [19,191]:assert roots.count(f'steps {k} degrees 37 ')==2
slack=re.findall('positive rounding slack (.*)',(cert/'pins.log').read_text())
assert len(slack)==4 and min(map(Q,slack))>Q('8.17e-38')
assert 96*Q(7,6)**2==Q(392,3) and 96*Q(5,2)**2==600
bern=re.findall('Bernstein .* upper (\\S+)',(cert/'lapse.log').read_text())
assert len(bern)==4 and max(map(Q,bern))==Q(20901077,90112)<232
for j,y in enumerate(bern):assert f'{j} {y}\n' in body
assert sum(map(len,data.values()))==4296
assert '4.37.1' in (cert/'lean.log').read_text()
assert (cert/'algebra.log').read_text().count(' ok\n')==37
print('Body decimal fields checked',i,'including',len(tested),'directed or nearest interval comparisons')
print('PASS numerical text, exact fractions, root widths, series and control counts')
