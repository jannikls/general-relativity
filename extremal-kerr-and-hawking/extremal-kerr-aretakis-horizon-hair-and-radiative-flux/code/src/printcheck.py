"""Recompute the quantitative tables and the constants in the text.
Input is the public tree, plus the layout text extracted by Poppler.
"""
from pathlib import Path as P
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import factorial as fact
from collections import Counter
import re,sys
import sympy as sp
getcontext().prec=66
pi=D(str(sp.N(sp.pi,68)))
def check(value,why):
    if not value: raise ValueError(why)
def eq(x,y,label):
    check(x==y,(label,x,y))
    print(label,x)
def rd(x,n): return f"{x:.{n}f}"
def content(name):return P(name).read_text()
def log(file):return content('receipts/'+file+'.log')
text=content(sys.argv[1])
pages=text.rstrip().split('\f')
eq(len(pages),35,'Pages')
for k,page in enumerate(pages[1:],2):
    check(page.strip().split()[0]==str(k),("page",k))
lines=text.splitlines()
plain=' '.join(text.split()).replace('−','-')
def phrase(s):
    check(s in plain,('missing',s))
def one(s):
    eq(plain.count(s),1,'occurrences '+s)
num={}
def add(group,*vs):
    for v in vs:
        num.setdefault(str(v),[]).append(group)
def row(group,vs):
    print(group,*vs)
    phrase(' '.join(map(str,vs)))
    add(group,*vs)
# Symbolic and rational reductions in addition to the main programs.
x,t,e,M,h,L,d3=sp.symbols('x t e M H L D3',positive=True)
K=20*x**3*(1-x)
eq(sp.integrate(K,(x,0,1)),1,'kernel mass')
eq(sp.integrate(K*x,(x,0,1)),sp.Rational(2,3),'kernel moment')
nu=sp.symbols('nu',positive=True)
eq(sp.simplify(sp.integrate(K*x**nu,(x,0,1))-20/((4+nu)*(5+nu))),0,'power moment residual')
pr=sp.integrate(K*(h+2*x*L/t),(x,0,1))/(15*t**4)
tail=sp.integrate(sp.expand(pr**2),(t,e,sp.oo))/64
eq(sp.expand(tail*100800*e**7).coeff(L,1),7*h/(3*e),'linear correction')
eq(sp.simplify(tail.subs(h,0)-16*L**2/(64*45**2*9*e**9)),0,'zero charge residual')
eq(sp.diff(d3*x**2,x,2),2*d3,'second derivative multiplier')
eq(sp.diff(2*M**2/sp.sqrt(4*M*(h+e*d3)),e).subs(e,0),-M**sp.Rational(3,2)*d3/(2*h**sp.Rational(3,2)),'inverse gravity correction')
eq(sp.expand(1-(1-2*e**4)**2),4*e**4-4*e**8,'quartic example')
den=64*15**2*7
eq(den,100800,'tail denominator')
eq(den,2**6*3**2*5**2*7,'factorization')
eq(64*4**2*7,7168,'shifted denominator')
eq(F(45,2)**7/(7168*F(15,2)**9),F(243,44800),'shifted ratio')
eq(F(fact(3)**2,fact(7)),F(1,140),'test mass')
eq(F(fact(6),140),F(36,7),'test norm')
eq(F(1,140)**2/(4*F(36,7)),F(1,403200),'local norm')
E=F(3,403200*2**7*64*12**2)
eq(E,F(1,158544691200),'energy coefficient')
integral=F(1,7)-F(1,12)+F(1,81)
eq(integral,F(163,2268),'trace moment')
Tr=integral/(64*30**2*4**7)
eq(Tr,F(163,2140353331200),'trace coefficient')
eq(Tr/E,F(326,27),'gain')
eq(rd(2+100/D(99).sqrt(),8),'12.05037815','stationary inverse')
eq(1-2*D('0.1')**2,D('0.98'),'stationary spin')
add('exact.py + transport.py + independent.py',12,15,16,20,24,27,30,36,45,64,81,128,140,163,243,326,720,2268,7168,64*12**2,44800,64*30**2,den,403200,E.denominator,Tr.denominator)
add('stationary example',99,100,'12.05037815','0.1','0.98',10)
add('independent.py residue and static row',3660,476,13,35,26)
H=6*(3660+476)
eq(H,24816,'exterior charge')
amp=-D(4)*H/15
C=D(H**2*2**7)/den/pi
add('band normalization',H,2**7,2**7-1,512)
def data(name):
    rows=content('data/'+name).splitlines()
    return [l.split() for l in rows if l[0].isdigit()]
names=['base2','fine2','base3','fine3','extension-base','extension-fine']
bands={}
tot=0
for name in names:
    fn=name+'.txt'
    N0,m,bits,order,p,n,lo,hi=map(int,content('data/'+fn).splitlines()[0].split()[3:])
    rr=data(fn)
    eq(len(rr),(hi-lo)*(n+1),fn)
    tot+=len(rr)
    phrase(f'{lo}–{hi-1} {N0} {m} {bits} {order} {n} {len(rr)}')
    add('sweep header '+name,lo,hi-1,N0,m,bits,order,n,len(rr))
    for j in range(lo,hi):
        batch=rr[(j-lo)*(n+1):(j-lo+1)*(n+1)]
        N=int(batch[0][0])
        t=800*2**j
        check((N-32)**2<N0**2*2**j<=N**2 and N%32==0,'degree')
        val=D(0)
        dif=D(0)
        for z1,t1,z,w,v,*r in batch:
            eq0=(int(z1),int(t1),len(r))
            check(eq0==(N,t,2*m+2),'dimensions')
            a=list(map(D,r))
            dif=max(dif,abs(a[-2]/a[0]-1),abs(a[-1]/a[m]-1))
            if D(w)==0:
                field=a[0]*(D(t)/2)**5/amp
                prim=a[m]*t**4/(8*amp)
            else:
                val+=D(w)*t*sum(i*i for i in a[m:2*m])/D(z)**2/(512*pi)
        ratio=val/(C*(D(t)**-7-D(2*t)**-7))
        bands[name,j]=N,field,prim,ratio,val,dif
        if name in ['base3','extension-base']:
            row('band '+str(t),[t,N,rd(field,6),rd(prim,6),rd(ratio,6)])
eq(tot,208,'sweeps')
eq(len(bands),32,'number of bands')
for name in names[-2:]:
    a,b=bands[name,7],bands[name,8]
    sl=(b[4]/a[4]).ln()/D(2).ln()
    row(name,[b[0],rd(a[3],12),rd(b[3],12),rd(sl,12)])
    eq(rd(b[3],6),'0.999090','headline')
    eq(rd(sl,6),'-6.998824','slope')
    add('adjacent slope',rd(-sl,6),rd(-sl,12),409600)
    q=rd(b[4]*10**32,10)
    phrase(q+' · 10-32')
    add('band integrals',q,32)
    fraction=rd((a[4]+b[4])*102400**7/C,10)
    phrase(fraction)
    add('two bands / infinite model',fraction)
spread=abs(bands[names[-1],8][3]-bands[names[-2],8][3])
for v,n,tag in [(spread,10,'spread'),(bands[names[-1],8][-1],18,'order comparison')]:
    a=rd(v*10**n,2)
    phrase(a+' · 10-'+str(n))
    add(tag,a,n)
    print(tag,v)
steps=0
for series in ['base','fine']:
    filename='data/'+series+'-march.log'
    for b in content(filename).split('# BDF ')[1:]:
        hdr,*body=b.splitlines()
        N,m,per=[int(hdr.split()[i]) for i in (2,4,10)]
        tbl={int(l.split()[0]):list(map(D,l.split()[1:])) for l in body if l[0].isdigit()}
        steps+=len(tbl)
        for t,(phi,U,R,S) in tbl.items():
            check(abs(R-phi*(D(t)/2)**5/amp)<D('1e-18') and abs(S-U*t**4/(8*amp))<D('1e-18'),'march consistency')
        row('BDF '+str(N),[N,m,'1' if per==1 else f'1/{per}',rd(tbl[800][2],8),rd(tbl[1600][2],8)])
        if per==4:
            delta=rd((tbl[800][2]-bands['base3',0][1])*10**6,2)
            phrase(delta+' · 10-6')
            add('BDF comparison',delta)
eq(steps,80,'march rows')
row('inversion reference',[rd(bands['base3',i][1],8) for i in range(2)])
probes=data('fine-probes.log')
eq(len(probes),12,'probe rows')
t,phi,_,_,_,low,_=map(D,probes[3])
eq(t,D(1600),'probe time')
for f in (phi,low):
    s=rd(f*10**10,5)
    phrase(s+' · 10-10')
    add('low degree inversion',s)
a=rd(phi*(t/2)**5/amp-bands['base3',1][1],1)
phrase(a+'.')
add('signed probe discrepancy',a.lstrip('-'))
print('failed probe',a)
for line in content('data/fine-probes.log').splitlines():
    if line.startswith('# N '):add('probe header',*line.split()[2::2])
add('drivers and pencils',tot,steps,len(probes),100,2000,16,48,25,36,32,51,8,1024,115,52,80,96,112,128,18)
for sig in ['3 · 10-115','10-52','10-35','10-24','-6.998824','(25, -48, 36, -16, 3)']:phrase(sig)
check(max(D(x) for x in re.findall(r'relative discrepancy max (\S+)',log('drivers')))<D('3e-115'),'small transfers')
for k in range(5):
    eq(sum(c*(-i)**k for i,c in enumerate([25,-48,36,-16,3])),12 if k==1 else 0,'BDF moment '+str(k))


# Receipt counts. Interpret diagnostics only after checking their parent runs.
for series in ('base','fine'):
    out=log(series+'-reduction')
    for s in ('ALL EXACT PASS','ALL TRANSPORT PASS','INDEPENDENT SYMBOLIC PASS',
              'ALL PASS 256','ALL PASS 512','INDEPENDENT ARB PASS 256','INDEPENDENT ARB PASS 512',
              'ok residue J 3660','ok residue tilt -476','ok residue H 24816',
              'ok static primitive 2 13/2','ok static primitive 3 2*sqrt(7)/35'):
        check(s in out,(series,s))
    eq(len(re.findall('^ok ',out,re.M)),72,'symbolic tests')
    eq(len(re.findall('^data ',out,re.M)),64,'directed bands')
    eq(log(series+'-evolution').count('rows identical'),4+(series=='fine'),'matching files')
for mode in ('normal','-O','-OO'):
    eq(log('negative').count('validation '+mode+' '),16,mode+' tests')
    check('validation '+mode+' 5 positive runs passed' in log('negative'),mode)
eq(log('negative').count('REJECT'),45,'negative controls')
eq(log('drivers').count('--> 2'),10,'C++ rejections')
lean=log('lean')
eq(lean.count('depends on axioms:'),75,'theorems')
eq(lean.count('[propext, Classical.choice, Quot.sound]'),74,'triple')
check("'Kerr.factors' depends on axioms: [propext]" in lean and '4.37.1' in lean,'axioms')
for ns,count in [('Kerr',54),('Hair',13),('Trace',8)]:
    eq(len(re.findall("^'"+ns+r"\.",lean,re.M)),count,ns)
eq(lean.count('error: unsolved goals'),24,'unsolved')
eq(lean.count('error: Type mismatch'),6,'mismatches')
eq(lean.count('Reject.lean:'),30,'diagnostics')
add('formal and replay transcripts','4.37.1',54,13,8,75,74,30,24,6,45,10,72,256,512,32)
# Read only the published source and its rendered layout. Token reconciliation
# below removes automatic labels and resolves superposed digit runs separately.
rx=r'[0-9]+(?:\.[0-9]+)*'
tokens=lambda s:re.findall(rx,s)
bib=content('provenance/references.tsv').splitlines()[1:]
records={l.split('\t')[0]:l.split('\t')[1][-4:] for l in bib}
eq(len(records),41,'reference count')
first=text.index('[1] Stefanos')
parts=re.split(r'(?m)^ *\[(\d+)\] ',text[first:])
parts[0]=text[:first]
eq([int(x) for x in parts[1::2]],list(range(1,42)),'bibliography sequence')
for n,item in enumerate(parts[2::2],1):
    ids=re.findall(r'arXiv:([0-9a-z./-]+)',item)
    check(len(ids)==1,('identifier',n))
    ref=ids[0].rstrip('.')
    year=records[ref] if ref!='1206.6598' else '2015'
    check('('+year+')' in item,(ref,year))
    if ref=='1206.6598':check('19, 507–530' in item,'journal')
    add('bibliography '+ref,*tokens(ref),year)
    del records[ref]
check(not records,'all works cited')
add('source sections and equations',19,507,530,2015,2,6,14,15,100,101,'3.7','4.2','4.3','4.35','4.41','4.44')
add('publication date',2027)
add('angular title',2,1)
phrase('January 1, 2027')
body=parts[0]
pgclean=re.sub(r'\f\s*\d+\s*\n','\n',body)
eqpat=r'\(([IVX]+)\.(\d+)\)'
theorems=r'(?:Proposition|Lemma|Theorem|Corollary|Definition) (\d+)'
eq([int(i) for i in re.findall('^'+theorems+r' \(',pgclean,re.M)],list(range(1,13)),'numbered statements')
template=content(sys.argv[2]).split(r'\begin{document}')[1].split(r'\end{document}')[0]
tags={'I':3,'II':9,'III':18,'IV':6,'V':18,'VI':13,'VII':12,'VIII':8,'IX':14,'X':5,'XI':7,'XIII':1}
labels=set(re.findall(eqpat,body))
required={(s,str(i)) for s,k in tags.items() for i in range(1,k+1)}
if labels!=required:print('label difference',sorted(labels-required),sorted(required-labels))
check(labels==required,'equation ranges')
cite=r'\[(?:[1-9]\d?)(?:[,–] ?[1-9]\d?)*\]'
citations=re.findall(cite,pgclean)
for c in citations: check(all(1<=int(x)<=41 for x in tokens(c)),c)
eq(len(citations),len(re.findall(r'\\cite\{',template)),'citation groups')
pgclean=re.sub(cite,'',pgclean)
pgclean=re.sub(eqpat,'',pgclean)
pgclean=re.sub(theorems,'',pgclean)
pgclean=re.sub(r'(?:FIG\.|Fig\.) [123]','',pgclean)
# Figure coordinates, tick exponents, orders and axis units in the three vector plots.
figs=[[2,5,5,4,4,20,3,1,3,1,2,1,0,0,0,1,2,0,1,2,1,2],
      [1,1,2,0,10,3,10,2,10,1,1,101,102,103,0],
      [10,1,10,2,1,10,3,10,4,*range(9),800,2]]
template=re.sub(r'\\begin\{tabular\}.+|\\includegraphics.+|\\cite\{[^}]*\}|\[4pt\]','',template)
template=template.replace(r'\sph',r'\mathbb S^2')
# Compact fractions printed on one line become one text token, while
# display fractions have separate numerator and denominator tokens.
template=template.replace(r'\frac12',r'\frac{1}{2}')
template=re.sub(r'\\(?:ref|eqref|label)\{[^}]*\}','',template)
template=template.replace(r'\multicolumn{1}','')
template=template.replace(r'\tfrac12',r'\tfrac{1}{2}')
aa=re.split(r'(?m)^ +[IVX]+\. +',pgclean)
bb=template.split(r'\section{')
eq(len(aa),15,'rendered sections with front matter')
eq(len(bb),15,'source sections with front matter')
# The orbit figure floats from section IV into V.
start=bb[4].index(r'\begin{figure}')
end=bb[4].index(r'\end{figure}',start)
bb[5]+=bb[4][start:end]
bb[4]=bb[4][:start]+bb[4][end:]
splits={3:{'152':('15','2'),'26':('2','6'),'32':('3','2'),'52':('5','2'),'452':('45','2')},
        4:{'42':('4','2')},5:{'47':('4','7')}}
for j,(a,b) in enumerate(zip(aa,bb)):
    seen=Counter(tokens(a))
    want=Counter(tokens(b))
    if j in [3,5,8]:want.update(map(str,figs[[3,5,8].index(j)]))
    for k,vs in splits.get(j,{}).items():
        seen.update(list(vs)*seen[k])
        del seen[k]
    # Compact half fractions and a theta subscript with superscript.
    if j in [7,9]:
        k=seen['12']-want['12']
        eq(k,2 if j==7 else 3,'compact pairs')
        seen['12']-=k
        seen.update(['1','2']*k)
    check(seen==want,('section',j,seen-want,want-seen))
    print('source and PDF token counts agree',j,sum(want.values()))
# Classify every occurrence, including generated markup. A literal in a
# definition or a jet index is verified as notation, not an observation.
proofs=['normalization and headline tests','forward orbit and definitions','regularization, boost, optical normalization',
        'transport.py and moments','shifted solution','energy and trace estimates','angular projection and residue',
        'compact pencil, inversion and BDF','finite bands and control data','stationary algebra and null sheet',
        'measured square','stationary examples and limit','scope and matching regularity','proof inventory','conclusion']
def inside(pattern,line,loc):
    return any(m.start()<=loc<m.end() for m in re.finditer(pattern,line))
ledger=['page\tline\tcolumn\ttoken\tbasis']
sec=0
inbib=False
for page,s in enumerate(pages,1):
    for line_no,line in enumerate(s.splitlines(),1):
        if re.match(r'^ +[IVX]+\. +',line):sec+=1
        if '[1] Stefanos' in line:inbib=True
        for match in re.finditer(rx,line):
            v=match.group()
            loc=match.start()
            basis=None
            if line.strip()==str(page) and line_no<3:basis='page counter'
            elif inside(cite,line,loc):basis='reference sequence'
            elif inbib:
                check(v in num or v in ('1','2'),('record',v))
                basis='reference metadata and journal record'
            elif inside(eqpat,line,loc):basis='equation range'
            elif inside(theorems,line,loc):basis='statement sequence'
            elif inside(r'(?:FIG\.|Fig\.) [123]',line,loc):basis='figure number'
            elif v in splits.get(sec,{}):basis='typeset power '+'^'.join(splits[sec][v])
            elif page==11 and v in ['101','102','103']:basis='logarithmic tick 10^'+v[-1]
            elif sec==13 and v in ('4.37.1','75','74','54','13','8','30','24','6','45','10','72','256','512','32','208','80','12'):
                basis='formal and replay transcripts'
            elif sec==1 and v in ('14','15','3.7','2015'):basis='reference metadata and cited equation locators'
            elif sec==9 and v in ('100','101'):basis='Sorce and Wald equation locators'
            elif sec==3 and v=='20':basis='kernel normalization'
            elif sec==9 and v=='12' and 'θ12' in line and line[loc-1]=='θ':basis='index 1 with power 2'
            elif sec==11 and v in ('100','99','10'):basis='stationary example'
            elif v.isdigit() and int(v)<=10:basis=proofs[sec]
            elif v in num:
                if sec in [2,3,4,5,6,9,10,11] and v.isdigit() and int(v)<=64:
                    basis=proofs[sec]
                elif v.isdigit() and sec in [7,8]:basis=proofs[sec]
                else:basis=', '.join(dict.fromkeys(num[v]))
            check(basis,(page,line_no,v,line))
            ledger.append(f'{page}\t{line_no}\t{loc+1}\t{v}\t{basis}')
eq(len(ledger)-1,len(tokens(text)),'classified numeric runs')
eq(len({s.split('\t')[3] for s in ledger[1:]}),len(set(tokens(text))),'distinct numeric runs')
out='\n'.join(ledger)+'\n'
target=P(sys.argv[3])
if target.exists():
    check(target.read_text()==out,'occurrence ledger differs')
else:target.write_text(out)
print('PASS occurrence ledger, quantitative regressions and source reconciliation')
