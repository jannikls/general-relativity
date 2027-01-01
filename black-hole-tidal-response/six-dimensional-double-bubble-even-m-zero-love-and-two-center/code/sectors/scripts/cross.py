"""Cross-check Arb with exact two-term Q + Q log(2) integration.
Also checks the 6 logged endpoint balls and the Lean transcripts."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import re
from pathlib import Path
from magnetic import *
from fractions import Fraction
def parse(x):
    m,r=map(Fraction,x.strip('[]').split(' +/- '))
    return (m-r,m+r)
small=Fraction('-0.0526293269847778725488752938077275736496')
big=Fraction('-0.0526293269847778725488752938077275736493')
def path(name):
    for root in ['.','logs','lean']:
        p=Path(root)/name
        if p.is_file():return p.read_text()
    raise ValueError(name)
def verifyLogs():
    for machine in ['alpha','beta','gamma']:
        log=path('arb_'+machine+'.log')
        endpoints=re.findall(r'^lo (\[.*?\]) hi (\[.*?\]) k2B',log,re.M)
        assert len(endpoints)==2 and re.findall(r'bits (\d+)',log)==['256','512']
        (L,H),(l,h)=[list(map(parse,pair)) for pair in endpoints]
        assert L[1]<small<l[0]<l[1]<h[0]<h[1]<big<H[0]
        print(machine,'both runs, logged endpoint balls strictly nested, 512 endpoints in stated interval')
    for tag in ['Reference','Audit']:
        file=path(tag+'.lean')
        assert not re.search(r'\b(sorry|axiom|admit|native_decide|unsafe)\b',file)
        ns=re.search('^namespace (.*)',file,re.M)[1]
        th=re.findall(r'^theorem (\w+)',file,re.M)
        log=path(tag.lower()+'.log')
        assert 'error:' not in log and 'sorryAx' not in log
        expect={'Reference':38,'Audit':105}[tag]
        assert len(th)==len(set(th))==log.count('depends on axioms:')==expect
        for n in th:
            ax=re.search(re.escape("'"+ns+'.'+n+"'")+r' depends on axioms: \[(.*?)\]',log)
            assert ax and set(ax[1].split(', '))<={'Classical.choice','Quot.sound','propext'},n
        print(tag,len(th),'standard axiom reports matched')
    pos=path('Audit.lean').splitlines()
    neg=path('Break.lean').splitlines()
    errors=re.findall(r'^Break.lean:(\d+):\d+: error: (.*)',path('break.log'),re.M)
    mutants=[i for i,x in enumerate(neg) if x.startswith('theorem mut_')]
    assert len(mutants)==len(errors)==path('break.log').count('error:')==50
    for i,(l,msg) in zip(mutants,errors):
        assert i+2==int(l) and msg=='unsolved goals'
        j=pos.index(neg[i].replace('mut_',''))
        assert pos[j+1]!=neg[i+1] and pos[j+1].split(' = ')[0]==neg[i+1].split(' = ')[0]
        assert pos[j+1].endswith(':= by ring') and neg[i+1].endswith(':= by ring')
        print(neg[i].split()[1], 'rejected at',l)
verifyLogs()
@lru_cache(None)
def ray_pair(i,k):
    # recursive use of x=(1+x)-1
    if i==0:
        if k==1:return Q(0),Q(1)
        return (Q(2)**(1-k)-1)/(1-k),Q(0)
    a,b=ray_pair(i-1,k-1)
    c,d=ray_pair(i-1,k)
    return a-c,b-d
def integrate(P,k):
    a=b=Q(0)
    for (i,j),v0 in P.terms():
        n=i+j+2-k
        assert n>0
        v0=v0/n
        for m in (i,j):
            x,y=ray_pair(m,k)
            a+=v0*x;b+=v0*y
    return a,b
ctx.prec=512
T=parametrix(17)
H=trial(T,34)
P=T+S**5*H
# independently form divergence (sum d[W*A*d(P/S^5)] - W*V*P/S^5)
Z=-Q(25,4)*S**3*W*P
for x,w in [(u,'u'),(v,'v')]:
    num=W*x*(1-x**2)*(S*P.derivative(w)-5*P)
    Z+=S*num.derivative(w)-6*num
assert Z==W*act(P,5)
a,b=integrate(Z*P,12)
c,d=integrate(Z**2/W,15)
# 2 atanh(1/3) with geometric majorant
N=200
L=2*sum(Q(1,(2*i+1)*3**(2*i+1)) for i in range(N))
U=L+Q(9,4*(2*N+1)*3**(2*N+1))
def fq(x):return Q(x.numerator,x.denominator)
for log2 in [L,U]:
    low=16*H[1,0]+96*(a+b*log2)
    high=low+Q(384,25)*(c+d*log2)
    assert fq(small)<low<high<fq(big)
print('Exact rational integration with 200-term log2 bounds confirms both endpoints independently of Arb integration')
