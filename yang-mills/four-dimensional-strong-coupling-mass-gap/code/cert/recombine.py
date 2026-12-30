"""Recombine the raw tables by a second route, with rational arithmetic throughout."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,comb
from collections import defaultdict
import json

def rows(file):
    return [s.split() for s in Path('logs/'+file+'.log').read_text().splitlines()]
D=json.loads(Path('logs/bounds.json').read_text())
A=D['SU2']
t,p,a,r=map(F,('.20128','.00436','.000837','1.00005'))
def exp_bounds(x):
    assert 0<=x<1
    s=sum(x**j/factorial(j) for j in range(13))
    return s,s+x**13/factorial(13)/(1-x/14)

def norm(i):
    loss={35:{},36:{}}
    step={};base={}
    power=None
    for label,*v in rows('memory'):
        if label=='power':power=int(v[0])
        if i!=power:continue
        if label=='step':step[int(v[0])]=tuple(map(int,v[1:]))
        if label=='quotient':nextq=F(int(v[1]),10**8)
        if label=='loss_base':
            args=dict(x.split('=') for x in v)
            base[int(args['iterate'])]=int(args['maximum'])
        if label=='loss':loss[int(v[0])][int(v[1])]=int(v[2])
    M,W=base[35],base[36]
    assert M==step[35][1] and W==step[36][1]
    c=F(step[36][-1],10**8)
    assert nextq==c and W<=c*M
    assert all(set(w)==set(range(1,14)) for w in loss.values())
    def direct(j):
        return min(max(c**(1-k), 1/(1-F(l,base[j])/c**k)) for k,l in loss[j].items() if l<base[j]*c**k)
    # Loss expressed as a fraction of the correct maximum before transfer.
    rho=W/(M*c)
    d=1-rho*(1-F(loss[36][7],W))
    b=F(2060 if i==1 else 1415,3000)
    B=(5**6-480+480*b)/5**6
    assert 0<=d<c**7
    return c,max(1/c**5,B/c**6,c**7/(c**7-d)),direct(35),direct(36)
(c,*C),(d,*E)=norm(1),norm(2)
assert (c,d)==(F('.99259949'),F('.98862864'))
c=F('.9926')
f=5*t
y=f*c
z=f*d
assert 0<z<y<1 and y==F('.99895264')
W=defaultdict(int)
prefix=tail=0
for k,*v in rows('strands')+rows('extended'):
    if k=='torus':
        _,h,n,diag,m=map(int,v)
        weight=(4 if h==0 else 8)*f**n/10**15
        prefix+=diag*weight
        if n==132:tail+=m*weight
    if k=='balanced':
        h,n,w=map(int,v[-3:])
        W[n]=max(W[n],w)
assert [W[i] for i in range(4,27,2)]==[0,4,1,60,476,3736,31145,274880,2378528,20901844,186326357,1673476903]
def R(n):
    return 5**n+24*sum(j*5**(j-1)*W[2*(n-j)] for j in range(1,n-1))
def poly(name,maxdeg=16):
    return sum(F(v)*t**int(n) for n,v in A[name].items() if int(n)<=maxdeg)
L=poly('ordinary',10)
U=poly('neutral',10)
J=poly('pairs')
Msmall=4*sum(w*t**i for i,w in zip([8,10,12],[16,116,988]))
ceil=lambda v:-(-v*10**12//1)
for j,(g,h) in enumerate(zip(C,E)):
    S=prefix+tail*h*((z*z-z**134)/(1-z*z)+z**132*y*y/(1-y*y))
    tail0=t**28*R(14)*(1+(g-1)*y*y)/(1-y*y)
    N=poly('neutral')+12*(tail0+sum(W[i]*t**i for i in range(14,27,2)))
    H=Msmall+24*(tail0+sum(R(i)*t**(2*i) for i in range(7,14)))
    M=H+4*max(t**4,8*t**6)
    P=N+J+(L-U)*H+(S-L)*M+(S-U)*M*(1/(1-2*S)-1)
    paths=30*t*(1+g*f/(1-y))
    assert S<F('.2') and P<p and paths<6060
    print(['seventh loss','direct 35','direct 36'][j],*[ceil(v) for v in [g,h,S,N,H,M,P,paths]],'in units of 10^-12')
    if not j:
        soft=P+(P-28*t**6)*exp_bounds(P)[1]/3
        assert {k:ceil(v) for k,v in zip('c C d D S S0 J small Mrest M P total paths'.split(),
                    [c,g,d,h,S,N,J,L,H,M,P,soft,paths])}==A['upper12']
        assert U>F('.00327') and ceil(P)==4355610063
    elif j==2:
        assert [ceil(v) for v in [g,h,S,N,H,M,P]]==[1043074061095,1065243432584,125920613790,3344520949,1235620425,7801040011,4356245294]
        assert S>F('.125892') and N>F('.00334451') and H>F('.0012356')
    else:assert ceil(P)==4356245294 and S>F('.125892') and N>F('.00334451') and H>F('.0012356')
assert (p-28*t**6)*exp_bounds(p)[1]/3<a and F('.200225')*r*exp_bounds(p+a)[1]<t
assert F('.412')**10>=F('1.03')**9*2**10/factorial(11)
prob=sum(F(n,6*5**i) for i,n in enumerate(A['obstruction']))
assert prob==F(100025186,3662109375)
b=F('.850')
assert 5*b/4*(1+b*b/12)*(1-b*b/8)*(1-prob/2)==F(454834040215647113,450000000000000000)>1
def u(b):
    def series(n):
        term=F(1);s=term
        for k in range(1,13):
            term*=b*b/(4*k*(k+n))
            s+=term
        ratio=b*b/(4*13*(13+n))
        return s,s+term*ratio/(1-ratio)
    a0,a1=series(1);b0,b1=series(2)
    return b*b0/(4*a1),b*b1/(4*a0)
def bracket(x,y,lo,hi):
    assert 5*u(F(x))[1]*hi<1<5*u(F(y))[0]*lo
bracket('.8241','.8242',*[v*c*r for v in exp_bounds(p+a)])
bracket('.8287','.8288',c,c)
loglo=2*sum(F(1,5)**k/k for k in range(1,20,2))
loghi=loglo+2*F(1,5)**21/(1-F(1,25))
bracket('.83190','.83191',1/exp_bounds(prob*loghi)[1],1/exp_bounds(prob*loglo)[0])
for rad,n in [(r,800020000),(F('1.0001'),400020000)]:
    x=rad-1
    l=x-x*x/2+x**3/3-x**4/4
    assert (n-1)*(l+x**5/5)<40000<n*l
B=D['SU3']
w=[F(n,10**28) for n in B['root']]
loads=[sum(x for k,x in enumerate(w) if k&(1<<i)) for i in range(6)]
restricted=max(sum(x for k,x in enumerate(w) if not k&m) for m in range(64) if m.bit_count()==2)
assert restricted==F(B['restricted'],B['scale'])<F('.00366')
assert sum(w)==F(B['V'],B['scale'])<F('.0087')
assert loads==[F(n,B['scale']) for n in B['edges']]
x1,x2=F('.003489'),F('.002942')
assert max(loads[:4])<x1 and max(loads[4:])<x2
T=F('.00366')+x1+x2/2+4*x1+x2
assert T==F('.025518') and F('1.0001')*exp_bounds(T)[1]<F('1.026')
assert max(map(F,B['tail']))<F('.995182')
print('Independent recombination passed')
