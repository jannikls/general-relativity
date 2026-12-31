"""Live source mutants. Test response to a sign-preserving normalization error too."""
from pathlib import Path
import math
import subprocess as sp
from scatter import solve,mid
from decimal import Decimal as D
from flint import arb as B,ctx
ctx.prec=220
def run(prog,s,stdin):
    Path('variant.cpp').write_text(s)
    sp.run(['sh','build.sh','variant'],check=True)
    return sp.run(['./variant','256','1'],input=stdin,capture_output=True,text=True)
ref={}
for row in open('evidence/points.txt'):
    a,h,l,m,w=map(float,row.split())
    E,G,_=solve(a,h,l,m,[w])
    X=abs((2*(1+math.sqrt(1-a*a))*w-a*m)*2*math.pi/math.sqrt(1-a*a))
    eta=-1 if h==.5 else 1
    n=1/(math.exp(X)-eta)
    sig=1 if w>a*m/(2*(1+math.sqrt(1-a*a))) else -1
    b=n-sig*G[0]/(math.exp(sig*X)-eta)
    def entropy(t):return eta*(1+eta*t)*math.log1p(eta*t)-t*math.log(t)
    ref[row.strip()]=G[0],entropy(n)-entropy(b)
code=Path('point.cpp').read_text()
for old,new in [('', ''),('4*bb*bb','3*bb*bb'),('1-thermal:-1-thermal','1:-1-thermal'),('1-thermal:-1-thermal','1-thermal:thermal')]:
    if old:assert code.count(old)==1
    p=run('point',code.replace(old,new),Path('evidence/points.txt').read_text())
    if p.returncode:
        assert new=='1-thermal:thermal' and 'mode positivity' in p.stderr
        print('native rejection',new,p.stderr.strip());continue
    fail=[]
    for row in p.stdout.splitlines():
        key,e,g,a,*_=row.split('\t')
        G,A=ref[key]
        fail.append(max(abs(mid(g)/G-1),abs(mid(a)-A)))
    assert len(fail)==24 and (max(fail)>1e-10)==bool(old)
    print(new or 'control','rejected by external comparator' if old else 'passed',sum(x>1e-10 for x in fail),'max error',max(fail))
for f in ['grav','photon','scalar']:
    txt=[]
    for line in open('evidence/sources.txt'):
        if line.startswith(f+' QA '):
            line=' '.join(line.split()[:4]+['0']*16)+'\n'
        txt.append(line)
    p=run('response',Path('response.cpp').read_text(),''.join(txt))
    assert p.returncode and 'FAIL all angles' in p.stderr
    print('isotropic replacement',f,p.stderr.strip())
# Display checks with outward input intervals
def format_equal(ball,token):
    t=D(token.replace('−','-'))
    half=D('0.5').scaleb(t.as_tuple().exponent)
    assert B(ball)>B(str(t-half)) and B(ball)<B(str(t+half)),(ball,token)
def mdtable(f):
    for line in Path(f+'.md').read_text().splitlines():
        if line.startswith('| '):yield [x.strip() for x in line.split('|')[1:-1]]
roots={x[0]:[x[i] for i in [1,3,4]] for x in (r.split('\t') for r in open('evidence/darwin.response.512')) if x[0].endswith((' QA',' HE'))}
order=['grav','pg','light','photon','full','scalar']
for name,r in zip(order,list(mdtable('README'))[1:],strict=True):
    v=roots[name+' QA']
    if name in ['scalar','photon']:v=v[::-1]
    for b,t in zip(v,r[1:4],strict=True):format_equal(b,t)
for name,r in zip(['grav','photon','pg','light','full','scalar'],list(mdtable('GRAVITON_SM_EXTENSION'))[1:7],strict=True):
    for key,j in [(' HE',1),(' QA',2)]:
        for b,t in zip(roots[name+key],r[j].split(' / '),strict=True):format_equal(b,t)
print('54 contact roundings OK')
allrows={tuple(x[0].split()[i] for i in [0,2]):x[2:4] for t in ['band','end'] for x in (r.split('\t') for r in open('evidence/darwin.'+t+'.512'))}
for f,rows in [('SCALAR_PROTRUSION_CERT',[('A','scalar'),('H0','scalar'),('H','scalar'),('H1','scalar'),('P0','pg'),('A','pg'),('P1','pg')]),('GRAVITON_SM_EXTENSION',list(zip('DEAFGH',['grav','photon','pg','light','full','scalar'])))]:
    group=[r for r in mdtable(f) if 'e−' in r[2]]
    for key,r in zip(rows,group,strict=True):
        for b,t in zip(allrows[key],r[2:4],strict=True):
            try:format_equal(b,t)
            except AssertionError:raise
    print('inspected',len(rows)*2,'values',f)
# Independent algebra of the radial substitution, curvature floor, and clocks.
import sympy as sy
r,p,w,a,b,m,L=sy.symbols('r p w a b m L',real=True)
Delta=r*r-2*r+a*a; K=w*(r*r+a*a)-a*m
U=(-b*Delta.diff(r)-sy.I*K)/Delta
V=(K*K-2*sy.I*b*(r-1)*K)/Delta+4*sy.I*b*w*r-L
zeroth=Delta*(U*U+U.diff(r))+(b+1)*Delta.diff(r)*U+V
assert sy.cancel(zeroth-((4*b-2)*sy.I*w*r-L-2*b))==0
assert sy.cancel(2*Delta*U+(b+1)*Delta.diff(r)-((1-b)*Delta.diff(r)-2*sy.I*K))==0
s=sy.symbols('s')
assert sy.simplify((3-2*sy.sqrt(2))/4-s*(1-s)/(4*(1+s))-(s+1-sy.sqrt(2))**2/(4*(1+s)))==0
print('two transformed radial coefficients, potential floor identity OK')
print('clocks',*(2*u.sqrt()/(1+u) for u in [B(2),B(3)/2]))
print('Airy constant',2*B(3)**(B(1)/3)*(B(2)/3).gamma()/(B(1)/3).gamma())
print('collision coefficient',8*B.pi()*B('0.0027'))
