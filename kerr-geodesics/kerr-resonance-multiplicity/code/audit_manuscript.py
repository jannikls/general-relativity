"""Compare the paper with a fresh run. Usage from code/: python3 -B audit_manuscript.py FILE.tex"""
if not __debug__: raise RuntimeError("Run without -O")
from pathlib import Path
from fractions import Fraction as R
import re,sys

assert len(sys.argv)==2
tex=Path(sys.argv[1]).read_text()
body=tex.split(r'\begin{document}')[1].split(r'\begin{thebibliography}')[0]
log=Path("logs/verification.log").read_text()
assert set(re.findall(r"^rejected -O (\S+)$",log,re.M))=={p.name for p in Path(".").glob("*.py")}
assert log.endswith("All checks passed.\n") and "ALL PANELS VERIFIED" in log
def between(a,b,text=body):
    return text.split(a,1)[1].split(b,1)[0]
def need(*items):
    for x in items:assert x in body,x
def row(text):
    assert re.sub(r'\s','',text) in re.sub(r'\s','',body),text
def nums(s):return re.findall(r'(?<!\d)\d+\.\d+',s)
def logged(pattern):
    return re.search(pattern,log,re.M).groups()
# Decimal strings are accounted for individually below, before an exhaustive scan.
accounted=set()
def claim(*xs):
    for x in xs:
        need(x)
        accounted.add(x)
def exact(text,ratios):
    dec=nums(text)
    assert list(map(R,dec))==list(map(R,ratios)),(dec,ratios)
    claim(*dec)

witness=between(r'\label{sub:triple}',r'\begin{figure}')
labels=re.findall(r'^labels (\S+) (\S+) (\S+)',log,re.M)
exact(between('(a,E,L)=(',')',witness),labels[0])
boxes=re.findall(r'Fraction\((\d+), (\d+)\)',log)
assert list(map(R,re.findall(r'\d+(?:\.\d+)?',between('descending order, in',r'\]',witness))))==[R(int(n),int(d)) for n,d in boxes]
claim(*nums(between('descending order, in',r'\]',witness)))
out=re.findall(r'^(\d+/\d+) (\d+)/100000000000 (\d+)/100000000000$',log,re.M)
data=re.findall(r'(0\.\d+)\s*&(\d+)&(\d+)',witness)
assert len(out)==len(data)==4
for j,((q,l,h),(x,y,z)) in enumerate(zip(out,data)):
    assert R(q)==R(x) and (y,z)==(l,h)
    assert (int(h)<4*10**10 if j%2==0 else int(l)>4*10**10)
    claim(x)
pairs=[tuple(map(int,m)) for m in re.findall(r'^Q times 10\^16 (\d+) .*enclosed by (-?\d+) (-?\d+)',log,re.M)]
centers=nums(between(r'\label{eq:three}',r'\end{equation}'))
assert len(centers)==3 and len(pairs)==6
for c,(q,l,h),(q2,l2,h2) in zip(centers,pairs[::2],pairs[1::2]):
    assert q2-q==200 and R(q2+q,2*10**16)==R(c)
    assert h<0<l2 or h2<0<l
claim(*centers)
end=between(r'\label{sub:end}',r'\section{Elementary')
exact(between('(a,E,L)=(',')',end),labels[1])
exact(between('On\n',' the endpoint signs',end),logged(r'^spherical r bounds (\S+) (\S+)'))
exact(between('lies in ', ' and',end),logged(r'^spherical .* Q bounds (\S+) (\S+)'))
claim(*logged(r'^Spherical limit +nu < (\S+)\nInterior Q=(\S+) +nu > (\S+)'))
claim(*['0'+x for x in logged(r'^Brink interior > (\S+) and spherical limit < (\S+)')])
print("Rational witnesses: labels, common brackets, four interval rows, three centers and both endpoint comparisons OK")

assert re.findall(r'subboxes (\d+) (\d+)',log)==[('24','1'),('1','1'),('1','1')]
need('$24,1,1$',r'\sqrt8/3',r'1173/10000',r'81q^3/2')
rat,approx=logged(r'^a\^2 <= (\S+) (\S+)')
need(rat)
assert R(approx)**2<R(rat)<(R(approx)+R(1,10**16))**2
claim(approx)
mins=list(dict.fromkeys(re.findall(r'^barrier d 93/128 p \S+ min (\S+)',log,re.M)))
assert len(mins)==3
row(mins[0]+r',\quad '+mins[2]+r',\quad '+mins[1])
print("Bernstein leaves, threshold, barrier minima and symbolic checks OK")

spins=re.findall(r'^spin (0\.\d{126}) error < 4e-127$',log,re.M)
assert len(spins)==2
for t,val in zip(('af','ac'),spins):
    chunks=[val[0:44],val[44:86],val[86:128]]
    row('$\\'+t+'$ & '+chunks[0]+r'\\ & '+chunks[1]+r'\\ & '+chunks[2])
    claim(chunks[0],val[:12])
    need('\\'+t+'='+val[:12]+r'\ldots')
need(r'4\cdot10^{-127}')
rect=re.findall(r'^rectangle (.*) norm < 0.95$',log,re.M)
assert len(rect)==2
for name,part in zip(('fold','cusp'),rect):
    strings=[x.rstrip('0') for x in re.findall(r'\[(0\.\d+) ',part)]
    claim(*strings)
    row(r'\eqref{eq:'+name+'}&[%s,%s]&[%s,%s]'%tuple(strings))
tiles=re.findall('injectivity tiles (\\d+)',log)
assert len(tiles)==2
need('using $%s$ and $%s$ tiles'%tuple(tiles))
for prefix,lo,hi in [('D*dF/dQ','0.146',None),('det(delta,F,nu)','-0.00466','-0.00464')]:
    mid,err=map(R,logged('^'+re.escape(prefix)+r' \[(\S+) \+/- (\S+)\]'))
    assert R(lo)<mid-err
    claim(lo.lstrip('-'))
    if hi:
        assert mid+err<R(hi)
        claim(hi.lstrip('-'))
print("Both 126-place spins, truncations, rectangles, injectivity tiles, fold G and cusp determinant OK")

coeffs=[(int(i),int(v)) for i,v in re.findall(r'^ *(\d+) & (-?\d+)\\\\$',between(r'\label{tab:poly}',r'\bottomrule'),re.M)]
assert [i for i,v in coeffs]==list(range(18,-1,-1))
expr=logged(r'^V=a\^2 polynomial (.+)')[0].replace(' ','')
expect=''.join(f'{v:+d}'+('' if i==0 else '*V' if i==1 else '*V**'+str(i)) for i,v in coeffs)
assert expr==expect.lstrip('+')
def evaluate(a):
    s=0
    for i,c in coeffs:s=s*a*a+c
    return s
c=R(spins[1])
err=R(4,10**127)
assert evaluate(c-err)*evaluate(c+err)<0
assert 'V degree 18 unique in (0.99344,0.99345); a has degree 36' in log
claim('0.99344','0.99345')
need(r'degree $36$',r'degree $18$',r'(H_c^2-9)^8')
quad=between(r'\label{eq:quadratic}',r'\end{aligned}')
assert list(map(int,re.findall(r'\d+',quad)))==[0,13,4,3,3,49,2,51,180,2,2,3,5,3,5,2,3,45,3,2,2,15]
assert 'circular quadratic' in log
print("19 polynomial coefficients, degree, isolation and exact sign change at the squared 126-place cusp enclosure OK")

pointlines=re.findall(r'^rounded (\w+) (.+) error < 5e-18$',log,re.M)
assert len(pointlines)==4 and "corner in cusp rectangle" in log and "Enclosed target on fixed path" in log
for j,(key,vals) in enumerate(pointlines):
    name=['C_0','B_0','B_1','B_2'][j]
    a,e,l,q,nu=['0'+x if x.startswith('.') else x for x in vals.split()]
    row('$'+name+'$ &'+a+'&'+e+'&'+(nu if j==0 else '$2/5$')+r'\\')
    row('$'+name+'$ &'+l+'&'+q+'&')
    claim(*(x for x in (a,e,l,q) if '.' in x))
    if j==0: claim(nu)
    if j in (1,3):claim(a[:12])
assert len(re.findall(r'^(\w+) 64 panels',log,re.M))==2
for key in ('nuQQQ','U','S','da/dt','dQ/dt','dS/dt'):
    pairs=re.findall('^'+key+r' (-?\d+) (-?\d+)$',log,re.M)
    assert len(pairs)==2
    row('&'+'&'.join('['+','.join(z)+']' for z in pairs)+r'\\')
need(r'$5\cdot10^{-18}$',r'$64$ panels per path, $128$ in total',r'units of $10^{-6}$')
print("All four continuation rows, exact controls, six pairs of uniform panel ranges and total panels OK")

p,d,large=map(int,logged(r'^p (\d+)\nd (\d+)\nlarge d alone (\d+)'))
assert d-p==large
need('counter of $%d$'%d)
for label,val in [('Supplementary $p$ strip',p),('Large $d$ strip alone',large)]:
    row(label+'&'+str(val)+'& --')
runs=re.findall(r'^(?:tail|done) (\d+) depth (\d+)',log,re.M)
assert len(runs)==5
for label,(n,h) in zip([r'$\sigma\ge1$, derivative',r'$\sigma\ge1$, fold cutoff',r'$\sigma\le1$, derivative','Fold optimization','Cusp optimization'],runs):
    row(label+'&'+n+'&'+h)
assert log.count('-std=c++17 -O3 -fno-fast-math -ffp-contract=off')==4
print("All traversal counts, depths and compiler flags OK")
a,r,k,drift=logged(r'^cusp a=(\S+) slope=(\S+) critical=(\S+) drift=(\S+)')
claim(a,r,k,drift[1:])
need('$'+drift+'$', '$'+logged(r'^(\d+) fold/cusp samples')[0]+'$ sampled')
print("EMRI sample size, slope, critical slope and drift from archived rates OK")
for n in ('0.00655','0.0133','0.074','0.01','0.05','0.2','0.3','1.12','1.8','0.49','0.95'):
    assert n in log
    claim(n)
for lib,version in [('Python','3.12'),('sympy','1.14'),('python-flint','0.9')]:
    assert lib+' '+version in log
    claim(version)
assert 'Apple clang version 17.' in log
# Literature locator, checked against Xue, not a computed quantity.
assert r'\cite[Theorem~4.5 and Fig.~8]{Xue}' in body
extra=set(nums(body))-accounted-{'4.5'}
assert not extra,extra
for item in ['620','170','200','10^{-145}','10^{-146}','10^{-10}','10^{-32}','10^{-42}','10^{-24}',
             '10^{-14}','10^{11}','10^{-70}','10^{-80}','10^{90}','2^{-41}','2^{-46}','2^{-48}',
             '2^{-51}','2^{-53}','1/4096','26412','1/200','900','1000','17/128','93/128','29/32',
             '1/16','5/64','35/512','3/38','23/6','23/10']:
    need(item)
    token=item.replace('{','').replace('}','').replace('10^','1e')
    if item=='10^{-24}':token=str(10**24)
    if item=='10^{11}':token=str(10**11)
    assert token in log,token
print(len(accounted),"distinct decimal strings accounted for plus Xue locator. Proof parameters and software versions OK")
print("Manuscript audit passed.")
