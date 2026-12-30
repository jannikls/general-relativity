"""Cross-check the numerical tables, transcriptions, coordinate conventions and non-interval runs."""
from pathlib import Path
from decimal import Decimal as D,getcontext
from fractions import Fraction as F
import csv, json, math, re, sys
if not __debug__:raise SystemExit('Run without -O')
getcontext().prec=75
r=Path('records')
data=Path('numerics')
def load(f):
    with open(data/(f+'.csv')) as a:return list(csv.DictReader(a))
def check(v,s):
    assert abs(D(str(v))-D(s))<=D(5)*D(10)**(-len(s.split('.')[1])-1),(str(v),s)
def record(t,k):
    return next(l.split()[1:] for l in (r/(t+'-512.txt')).read_text().splitlines() if l.startswith(k+' '))
def compare(v,s):
    for x,y in zip(v,s.split(),strict=True):check(x,y)
g,p=F('.0299'),F('-.0364')
a=F(18,13)
pairs=[(F(0),g,p),(a,F('-.0154'),F('-.0342')),(F(6),F('1.3266'),F('.7521'))]
for j,(x,u,v) in enumerate(pairs):
    T=3*u+(3+x/2)*v
    e=(6+x/2)/20000
    if j==0:assert T==F('-.0195') and T+e<=F('-.0192')
    if j==1:assert F('-.172477')<T<F('-.1724769') and T+e<0
    if j==2:assert T==F('8.4924') and T-e>F('8.49')
pi=D('3.1415926535897932384626433832795028841971693993751')
g,p=D('.0299'),D('-.0364')
v=(-g/(2*p),-1/(16*pi*p),g/(32*pi*p*p))
compare(v,'0.4107143 0.5465486 0.2244753')
compare(v,'0.411 0.547 0.224')
# Monotone interval evaluation with independent endpoints, including the closed edges.
hlo=pi*pi*D('.02985'); phi=pi*pi*D('.03645')
assert D('3.5')-64*(4*hlo-35*phi/(192*(pi*pi*D('.03635')-pi*pi*D('.02995'))))<0
A,lam,H,P=map(D,record('table','center'))
compare([H/pi**2,P/pi**2],'-.01541704 -.03418072')
compare([H,P],'-.15216013303006101810 -.33735015202934347828')
q,lam0=map(D,record('table','origin'))
compare([q/(2*pi**2),lam0],'0.00206661131816759625 -6.71257')
g2,_,bad=record('checks','g2')
check(bad,'-0.683836')
check(abs((D(bad)-2*D(g2))/(1+lam0)),'.12')
h0,ha,pa,p0,R,P=map(D,record('cross','root'))
compare([h0/pi**2,p0/pi**2],' '.join(record('cross','phi')))
compare([R,P],'2.6061525614263624078650229302023042733505635 0.3281835761342976827928022554624137679036326')
Q=2*(17*R-6)/(27*(R-2)**2)
q=P*Q
U=5*(R+3)*((63+27*R-R**2)*P-R*(6-R)*(2*R+3)*q)/1728
v=(7*P+(R+6)*q)/2
k=R*(R-6)*(13*R-18)/768
b=9*(R-2)**2*U/(4*k*v)
w=(2*R-6)*q-P/2
V=(21+R)*P/192+(756-312*R-41*R**2)*q/1536
z=(V+U*w/v)/(k*(1-b))
sd=w+9*(R-2)**2*z/4
compare([v,sd,U,U/v,(V-k*z)/sd,b],'12.05423056 1.20552455 -2.31236 -0.19183000501497233 0.19183000501497233 0.8671255306')
assert abs(U/v+(V-k*z)/sd)<D('1e-60')
check(record('cross','lambda')[0],'1.5838081361')
print('PASS normalization, TT sign intervals, middle traces, two residues and exponents')
rows=[json.loads(l) for l in (data/'rect_grid.txt').read_text().splitlines() if l.startswith('{')]
assert {(a['s0'],a['s1']) for a in rows}=={(i/4,j/4) for i in range(-4,5) for j in range(-4,5)}
amplitudes=[D(a['A']) for a in rows]
compare([min(amplitudes),max(amplitudes)],'9.3154 9.5876')
assert max(abs(D(a['A'])-D(a['Aprev'])) for a in rows)<D('3e-11')
rows=load('scan')
assert len(rows)==52
compare([a['height'] for a in rows if a['slope']=='-0.06'],'0.044225 0.046463 0.047802 0.048516')
assert max(abs(D(a['residual'])) for a in rows)<D('1e-10')
for a,c in zip(rows[:4],['.0284005448289','.0293765142864','.0299434568373','.0302293269726']):
    assert D(a['height'])==D(c)
def experiments():
    rows=[json.loads(l) for l in (data/'integrators.jsonl').read_text().splitlines()]
    assert len(rows)==28
    for v in rows:
        assert v['scipy']=='1.15.3'
        if v['g0']=='.0299':
            check(v['b0'],'-.0154170');check(v['b1'],'-.0341807')
            if v['method']=='Radau' and v['rtol']==1e-12:
                assert v['status']==-1 and 'spacing' in v['msg']
            else:assert v['status']==0 and v['T_zeros']
    z=[v for v in rows if v['eps2']==.001 and v['g0']=='.0299']
    for v,t in zip(z[:5],['2.6657264 1.39791 .78963','2.6657264 1.40002 .79075','2.6657022 1.42233 .80269','2.6657264 1.39598 .78859','2.6657265 1.51361 .85156'],strict=True):
        compare([v['T_zeros'][0],v['phi6'],v['dphi6']],t)
    check(z[5]['rend'],'2.6657264')
    check(rows[3]['T_zeros'][0],'2.6657226')
    check(rows[11]['rend'],'2.6657226')
    compare([rows[13]['phi6'],rows[13]['dphi6']],'1.27915 .72722')
    assert rows[13]['phi6']<1.3266<rows[2]['phi6'] and rows[13]['dphi6']<.7521<rows[2]['dphi6']
    records=[v for v in rows if v['eps2']==.001 and v['method'] in ('DOP853','LSODA')]
    assert len(records)==20 and len({(v['g0'],v['g1'],v['method'],v['rtol']) for v in records})==20
    assert all(v['rend']==5.999999 and v['status']==0 for v in records)
    for v in rows:
        if v['g0']=='.0299' and v['method']!='Radau':
            assert .00521<v['S6']<.00523 and v['S_zeros'][-1]>v['T_zeros'][0]
    pts=[(D(str(v['phi6'])),D(str(v['dphi6']))) for v in records]
    X,Y=[sum(col)/len(col) for col in zip(*pts)]
    m=sum((x-X)*(y-Y) for x,y in pts)/sum((x-X)**2 for x,y in pts)
    c=Y-m*X
    compare([c,m,c+D('1.3266')*m],'.054707 .525720 .75213')
    assert max(abs(c+m*x-y) for x,y in pts)<D('.00025')
experiments()
print('PASS sample grid, offset and solver tables')
s=(data/'xing_six.txt').read_text()
H,P,q=map(D,re.search(r'h6 = ([.\d]+)  p6 = ([.\d]+)  q6 = ([.\d]+)',s).groups())
T=3*H+6*P;S=2*H-12*P+36*q
lam=6*(-256*H*H+256*H*P-3*H+1536*P*P+99*P)/(5*(H+2*P))
compare([H,P,q,T,S,lam,-256*(H-3*P)*(H-6*P+18*q)/(15*pi*pi)],'17.2617030151 9.608023 2.2451412 109.43 .052216 3581.55 .522')
assert 3581.54<float(lam)<3581.55
runs=[load(n) for n in ('coarse','fine','profile','alternate')]
compare([a[-1]['ratio'] for a in runs],'.07959046467634 .07959046467655 .07959046467656 .07959046467655')
a,b,c,d=runs
assert len(c)==9201
assert max(abs(D(x['q'])-D(y['q'])) for x,y in zip(b,c[::2],strict=True))<D('1.2e-9')
for v in c:
    x,H,P,q,T,S,rate,ratio=map(D,v.values())
    assert T>0 and S>0 and rate>0 and 6<=x<=50
    assert abs(H/(pi*pi*x*x)-ratio)<D('1e-15')
    assert abs(3*H+(3+x/2)*P-T)<D('1e-10')
    assert abs(2*H+(3-5*x/2)*P+9*(x-2)**2*q/4-S)<D('1e-10')
    if x>6:
        g=5*x*(x+3)*(6-x)*(2*x+3)/1728
        u=5*(x+3)*(63+27*x-x*x)*P/1728-g*q
        k=x*(x-6)*(13*x-18)/768
        rate0=((756-x*(312+41*x))/1536+9*(x-2)**2/4*(u/T-4*H+2*x*P)-g*S/T)/k
        assert abs(rate-rate0)<D('1e-9')*rate
m=min(c,key=lambda v:D(v['S']))
compare([m['r'],m['S']],'6.895 .05118')
for x,s in [(7,'27.955 11.743 160.19 .05119 4482.1 .0578043'),(9,'55.289 15.493 282.06 .05568 1844.7 .0691598'),(17,'227.393 26.835 990.78 2.101 37.24 .0797224'),('17.3','235.499 27.215 1023.55 121.01 6.66 .0797255'),(18,'254.924 28.297 1104.33 225.49 2.07 .0797197'),(30,'707.485 47.129 2970.77 789.48 3.43 .0796480'),(50,'1963.816 78.502 8089.50 2480.53 5.95 .0795905')]:
    v=next(v for v in c if D(v['r'])==D(x))
    compare([v[f] for f in ('h','p','T','S','rate','ratio')],s)
lit=[l.split('\t') for l in (r/'literature.tsv').read_text().splitlines()]
assert len(lit)==133 and max(a[1] for a in lit)=='2026-11-30'
assert {a[0] for a in lit}=={l.split('\t')[0] for l in Path('scripts/inspire.tsv').read_text().splitlines()}
print('PASS endpoint arithmetic, all profile nodes, mesh comparisons, numerical table and literature inventory')
rows=list(csv.DictReader((r/'matches.csv').open()))
posted=[]
for fn in ['map','landmarks','pairs']:
    for line in (r/(fn+'-512.txt')).read_text().splitlines():
        if line.startswith(('row ','pair ')):
            v=line.split()
            posted.append([D('-0.0'+v[1])]+list(map(D,v[2:7])))
assert sorted(posted)==sorted(list(map(D,row.values())) for row in rows) and len(rows)==24
for s in ('a','b'):
    hist=(data/('sep_'+s+'.txt')).read_text().splitlines()
    assert 'reached rend=50.0' in hist[-3]
    assert all(float(v)>0 for v in re.findall(r' [TS]=(\S+)', ' '.join(hist)))
    check(hist[-2].split('=')[-1],'.07959' if s=='a' else '.07967')
assert '1.19956526370579' in (data/'bisect17.txt').read_text()
assert '1.19956526370515' in (data/'sep_a.txt').read_text()
assert '0.0498177' in (data/'e2line_b.txt').read_text()
print('PASS 24 matching rows and finite-range numerical diagnostics')
