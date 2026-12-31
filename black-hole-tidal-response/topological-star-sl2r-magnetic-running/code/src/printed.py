"""Check the article transcript with the paired sources and certificate records."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import sys
if len(sys.argv) != 2:
    raise SystemExit("Supply the directory with the prepared article transcript.")
identifiers = """
2011.08851
2012.13407
2305.15105
2305.14412
2406.19327
2612.13853
2406.19330
2504.12235
2510.05200
2510.05217
2611.39975
2007.01743
2212.07504
1905.05194
2102.08917
2103.01234
2209.02091
2502.02694
2105.01069
2203.08832
2112.08400
2602.00349
0710.1192
0903.1645
0912.3199
2410.03542
2410.10952
2410.11014
gr-qc/0407050
2610.01152
2611.00545
"""
from collections import Counter
import re, pathlib, hashlib, csv
from fractions import Fraction as F
from decimal import Decimal as D
P=pathlib.Path
def read(n):
    base = P(__file__).resolve().parents[1] if n.startswith("evidence/") else P(sys.argv[1])
    return (base/n).read_text(encoding="utf-8")
def log(n):return read('evidence/'+n+'.log')
def nums(t):return re.findall(r'\d+(?:\.\d+)*',t.replace('4,246','4246'))
def count(t):return Counter(nums(t))
raw=read('raw')
tex=read('manuscript.tex').split(r'\begin{document}')[1].split(r'\bibliographystyle')[0]
aux=read('manuscript.aux')
pages=raw.strip().split('\f')
assert len(pages)==31
for n,p in enumerate(pages[1:],2):assert p.startswith(str(n)+'\n')
t=pages[0]+''.join('\n'+p.split('\n',1)[1] for p in pages[1:])
# Separate typeset scripts that Poppler joins to a numerical base.
changes=[('03×3','0 3×3'),('=\n26\n180','=\n2 6\n180'),('226−pbit','2 26−pbit')]
for a,b in changes:
 assert t.count(a)==1
 t=t.replace(a,b)
print('Numeric comparison of the printed article with the reference calculations')
print('Poppler raw text SHA-256',hashlib.sha256(raw.encode()).hexdigest())
print('Pages',len(pages),'raw tokens',len(nums(raw)),'normalized',len(nums(t))+30)
print('Numbers use decimal points and dotted version components. A thousands comma is internal.')
print('Three merged bases and scripts were separated: zero matrix of size 3 by 3, 2^6 and 2^(26-p).')
# References and layout counters.
t,bib=t.split('[1] I. Bah and P. Heidmann,')
bib='[1] I. Bah and P. Heidmann,'+bib
refs=re.findall(r'arXiv:((?:gr-qc/)?[\d.]+(?:v1)?)\s*\((\d{4})\)',bib)
assert sorted(i.removesuffix('v1') for i,y in refs)==sorted(identifiers.split())
for i,y in refs:
 assert y==('2004' if i.startswith('gr-') else '20'+i[:2])
assert re.findall(r'\[(\d+)\]',bib)==list(map(str,range(1,32)))
assert len(nums(bib))==97, nums(bib)
labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}',aux))
citekeys=dict(re.findall(r'\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
cs=[list(map(int,re.findall(r'\d+',a))) for a in re.findall(r'\[([0-9 ,–]+)\]',t)]
target=[]
for a in re.findall(r'\\cite\{(.*?)\}',tex):
 l=[int(citekeys[k]) for k in a.split(',')]
 if len(l)>2 and max(l)-min(l)+1==len(l):l=[min(l),max(l)]
 target.append(l)
assert cs==target,(cs,target)
t=re.sub(r'\[[0-9 ,–]+\]','',t)
eq=re.findall(r'\(([IVX]+|[ABC])\.(\d+)\)',t)
eqs=Counter('.'.join(e) for e in eq)
eqs.subtract(labels[l] for l in re.findall(r'\\eqref\{([^}]+)\}',tex))
for a in dict(eq):
 r=[int(n.split('.')[1]) for n in eqs.elements() if n.startswith(a+'.')]
 assert sorted(r)==list(range(1,max(r)+1)),(a,r)
assert min(eqs.values())>=0,eqs
t=re.sub(r'\((?:[IVX]+|[ABC])\.\d+\)','',t)
t=t.replace('Fig-\nure','Figure')
for name,expected in [(r'Theorem',[1,2,1,3,4,5]),(r'Definition',[1,2,2]),('Proposition',[1]),('Lemma',[1,1]),(r'FIG\.',[1,2,3]),(r'Fig(?:ure|\.)',[1,2,3])]:
 pattern=name+r'\s+(\d+)'
 assert list(map(int,re.findall(pattern,t)))==expected,(name,re.findall(pattern,t))
 t=re.sub(pattern,'',t)
assert re.findall(r'^(\d)\. [A-Z]',t.split('Appendix A:')[1],re.M)==list('12121234')
before,after=t.split('Appendix A:')
t=before+'Appendix A:'+re.sub(r'^\d\. (?=[A-Z])','',after,flags=re.M)
print('Cross-references and counters checked:',len(eq),'equation labels or references,',len(cs),'citation groups,',len(refs),'bibliography entries.')
tex=re.sub(r'\\(?:label|eqref|ref|cite|includegraphics(?:\[.*?\])?)\{[^}]+\}','',tex)
tex=re.sub(r'\\tfrac(\d)(\d)',r'\1 \2',tex)
tex=re.sub(r'\d+(?:\.\d+)?pt','',tex)
tex=tex.replace(r'\texorpdfstring{$\SL$}{SL(2,R)}','SL(2,R)').replace(r'\SL','SL(2,R)')
tc=re.split(r'\\section\{',tex)
pc=re.split(r'^(?:[IVX]+\. [A-Z]|Appendix [ABC]:)',t,flags=re.M)
assert len(tc)==len(pc)==18,(len(tc),len(pc))
counts=[]
for i,(a,b) in enumerate(zip(tc,pc)):
 x,y=count(a),count(b)
 if i in (5,7,11):
  stem={5:'weights',7:'magnetic',11:'response'}[i]
  x.update(nums(read(stem+'.labels')))
 assert x==y,('DIFF',i,'only source',x-y,'only print',y-x)
 counts.append(sum(y.values()))
print('Per-section token counts',counts)

total=len(nums(raw))+len(changes)
body=sum(counts)
structural=30+len(nums(bib))+sum(map(len,cs))+len(eq)+8+6+3+1+2+6
assert total==body+structural,(total,body,structural)
print('Numeric multisets match typesetting sources by section, including independently extracted figure labels.')
print('Layout, citations and reference metadata',structural,'body and figures',body)
def part(head,n):
 return [l.replace('−','-').split() for l in raw.split(head+'\n')[1].splitlines()[:n]]
def data(stem):
 return [tuple(map(int,l.split())) for l in read('evidence/'+stem+'.dat').splitlines()]
# Matrix support, term counts and number of formal rows, by degree.
qs=list(csv.reader(read('evidence/quotients.tsv').splitlines(),delimiter='\t'))[1:]
terms=data('coefficients')
coverage=part('ℓ Nonzero Zero Terms Rows',6)
for ell in range(1,6):
 nn=sum(int(l)==ell and q!='0' for l,i,j,q in qs)
 nt=sum(v[0]==ell for v in terms)
 nr=log('rows').count('Resonance.row_'+str(ell)+'_')
 assert list(map(int,coverage[ell-1]))==[ell,nn,16-nn,nt,nr]
 assert nr==4*(2*ell+1)
assert coverage[-1]==['Total','64','16','632','140']
assert len(qs)==80 and sum(q[-1]!='0' for q in qs)==64 and len(terms)==632
assert [z[3:] for z in terms if z[:3]==(2,0,0)]==[(3,2,0,-3,20)]
assert '72*(-b + s)**3' in log('electric')
assert log('electric').count('full 5D tensor lift and conicity OK')==3
print('Magnetic support, quotient monomials, recurrence rows and quadrupole coefficient agree.')
# Reconstruct the radial numerator and both finite parts using rational arithmetic.
import sympy as S
b,s,r=S.symbols('b s r')
entries=data('density')
d={(i,a):n for i,a,c,n in entries if i+a+c==8}
assert len(d)==len(entries)==32
for row in part('i 0 1 2 3 4 5',8):
 i=int(row[0])
 assert row[1:]==[str(d.get((i,a),'—')) for a in range(6)]
N=sum(n*r**i*b**a*s**c for i,a,c,n in entries)
poly,rem=S.div(N,(r-s)**2,r)
A=S.integrate(poly,r)/240
pole=rem.subs(r,s)/240
beta=-rem.diff(r)/480
assert S.expand(beta-s**3*(b-s)**2*(b+4*s)*(3*b+2*s)/240)==0
assert S.expand(pole-s**3*(s-b)**3*(b+2*s)**2/240)==0
hor=sum(S.Rational(n,k)*b**a*s**c for a,c,n,k in data('horizon'))
assert S.expand(720*hor-s**3*(s-b)**2*(37*b**2+154*b*s+28*s**2))==0
star=S.cancel((A.subs(r,b)-pole/(b-s))/2)
hole=S.cancel((A.subs(r,s)+hor)/2)
for j,row in enumerate(part('Monomial Star String',8)):
 key=(b**(7-j)*s**j)
 assert row[0]==str(key).replace('*','')
 assert list(map(int,row[1:]))==[S.Poly(50400*x,b,s).coeff_monomial(key) for x in (star,hole)]
quartic=S.Poly(S.cancel(-50400*(star-hole)/(b-s)**3),b,s)
assert quartic.coeffs()==[65,496,1384,2099,856]
assert (star-hole).subs({b:2,s:1})==S.Rational(-7799,25200)
assert 4**7*star.subs({b:1,s:0})/2==S.Rational(-3328,315)
assert 2**7*hole.subs({b:0,s:1})/2==S.Rational(-872,1575)
assert 2**7*beta.subs({b:0,s:1})/2==S.Rational(32,15)
assert beta.subs({b:0,s:1})*2**6/6==S.Rational(16,45)
print('Density table: 32 nonzero terms. Both degree-seven polynomials, gap factor, horizon constant, neutral limits and heating agree.')
# Check the entire printed samples against every interval log, including radii.
from decimal import getcontext
getcontext().prec=85
def fits(d,v,places):
 value=D(d)
 assert d==format(value,'.%df'%places)
 rad=D(5).scaleb(-places-1)
 lo,hi=(D(v[0])-D(v[1] or '0'),D(v[0])+D(v[1] or '0'))
 assert value-rad<lo<=hi<value+rad,(d,v)
samples=part('s/b c⋆(b) F⋆ − FH',8)+part('b/s FH Γ',4)
for platform in ['linux','limited','darwin','linux-sanitized','darwin-sanitized']:
 lines=log(platform).splitlines()
 results=[x for x in lines if x.startswith(('star s=','string b='))]
 assert len(results)==24
 for row,entry in zip(samples*2,results):
  vals=re.findall(r'=\[?(-?[\d.]+(?:e-\d+)?)(?: \+/- ([\d.]+e-\d+))?',entry)
  assert len(vals)==len(row)==3,entry
  for i,(a,v) in enumerate(zip(row,vals)): fits(a,v,1 if i==0 else 8)
 assert [x for x in lines if x.startswith('PASS tests=')]==['PASS tests=4246 magnetic=1200 quadratures=12 precision='+str(k) for k in (256,512)]
print('12 rows of signed samples including both outputs and the input ratio agree with all ten precision records.')
assert 'slots 175 nonzero 155 odd projections 81 extra normal monopole slots 13' in log('parity')
x=S.Symbol('x')
for m,v,right in [(0,6*x**3-9*x/2,36*x**3-18*x),(1,3*x**2/2-S.Rational(3,4),9*x**2)]:
 assert S.expand((x*x-1)*v.diff(x,2)+2*(m+1)*x*v.diff(x)+(m*(m+1)-6)*v-right)==0
for ratio,answer in [(F(3,2),F('1.53125')),(F(2),F(4))]:
 assert (ratio-1)*(ratio+2)**2/4==answer
assert [log('lean').count('depends on axioms:'),log('rows').count('depends on axioms:')]==[73,142]
assert log('mutation').count('REJECT ')==30 and log('breakdata').count('REJECT ')==7
assert 'system (109, 26)' in log('flux') and 'system (43, 11)' in log('flux')
assert 'Frobenius rows 12 rank 7 unknowns 12' in log('horizon')
assert [len(re.findall('^'+k+' ',log('reduce'),re.M)) for k in 'PQR']==[8,18,30]
print('Parity counts, worked polynomial inversions, spin limits, system sizes, theorem counts and sensitivity counts agree.')
print('This is a numerical transcription check. Matching literal counts alone does not check the algebra or the order of factors.')
print('PASS',total,'of',total,'normalized tokens, unmatched 0.')
