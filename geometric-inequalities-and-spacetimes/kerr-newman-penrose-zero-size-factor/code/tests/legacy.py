"""Re-derive legacy prices by four-point Gauss quadrature on each polynomial piece."""
if not __debug__:raise SystemExit("Assertions required")
import json
from fractions import Fraction
from itertools import groupby
from pathlib import Path
from flint import fmpq as Q, arb as A,ctx
ctx.threads=1
def r(a,b=1):return A(Q(a,b))
def rat(s):
    f=Fraction(s)
    return Q(f.numerator,f.denominator)
def pack(file):
    d=json.load(open(file),parse_float=str)
    J=rat(d['j']);X=[rat(i) for i in d['x']][1:]
    S=[rat(i) for i in d['S']]
    assert X[0]==Q(3,10) and X[-1]==30 and S[0]==0
    assert len(S)==len(d['w'])==18 and all(i<j for i,j in zip(S,S[1:]))
    dx=[A(y/x).log() for x,y in zip(X,X[1:])]
    assert all(v>0 for v in dx)
    H=[];P=[];W=[];K=[]
    for i,row in enumerate(d['w']):
        assert rat(row['p'][0])==0 and rat(row['s'])>0
        p=[rat(num) for num in row['p'][1:]]
        assert len(p)==len(dx) and min(p)>=0
        hs=[r(1,5000)+sum((A(l)*w for l,w in zip(p[t:],dx[t:])),A(0)) for t in range(len(X))]
        H.append(hs);P.append(p);W.append(A(rat(row['s'])))
        K.append([(A(2*l)*(1-2*J*J*l/(1+8*hs[t+1]*J*J))).sqrt() for t,l in enumerate(p)])
        assert all(y.is_finite() for y in K[-1])
    for i in range(17):
        for j in (i,i+1):
            for t,y in enumerate(H[j]):
                ydot=(H[i][t]-H[i+1][t])*S[j]/(S[i+1]-S[i])
                assert 2*y>ydot
                for l in P[j][max(0,t-1):t+1]:
                    assert (2*y-ydot)*(8*y+1/(J*J))>A(l*l)
    def good(F,L,tail=False):
        pts=[x for x in X if x<L]+[L]
        def rem(x):
            if x==F:return A(0)
            a=A(x/F)
            return A(F)/2*(a.acos()-a*A(1-(x/F)**2).sqrt())
        vals=[rem(x) for x in pts]
        widths=[x-y for x,y in zip(vals,vals[1:])]
        for i,k in enumerate(K):
            y=sum((l*w for l,w in zip(k,widths)),A(0))+(0 if tail else A(1/F))
            if not y>W[i]*A(1+S[min(17,i+1)]/(2*F*F)).sqrt():return False
        return True
    assert good(Q(30),Q(30),True)
    stack=[(X[0],X[-1])];n=0
    while stack:
        l,h=stack.pop()
        if good(h,l) and good(l,l):n+=1
        else:
            assert h-l>Q(1,10**11)
            m=(3*l+2*h)/5
            stack.extend([(l,m),(m,h)])
    print('family',J,'18 profiles 17 transitions',n,'radius boxes')
    return J,list(map(A,S)),W,[h[0] for h in H]
def verify():
    packs=sorted([pack(f) for f in Path('weights/legacy').glob('*.json')],key=lambda p:p[0])
    assert len(packs)==6
    quadrature=[]
    for k in (-1,1):
        a=((3+2*k*r(6,5).sqrt())/7).sqrt()
        w=(18-k*A(30).sqrt())/36
        quadrature.extend([(a,w),(-a,w)])
    def caps(l,h,s,t,n,depth=0):
        assert depth<20 and s*s*(l+n)<2 and t*t*(h+n)<2
        if s*s*(h+n)+2*s*t*(l+n)<6 and t*t*(l+n)+2*s*t*(h+n)<6:return
        m=(l+h)/2;u=(s+t)/2
        caps(l,m,s,u,n,depth+1);caps(m,h,u,t,n,depth+1)
    def price(a,b,p,j,n,t):
        top,S,W,H=p
        assert j<=top and n>0 and A.pi()>t>0
        g=(t-(2*t).sin()/2)/(t.sin()**2)
        assert n*t+4*a*g>8*j
        shift=2*b*g*g*t.sin()**2/(t*t-t.sin()**2)
        assert S[-1]>shift>0
        result=A(0)
        for i,(l,h) in enumerate(zip(S,S[1:])):
            assert h>shift or h<shift
            def evalat(w,x):return ((h-x)*w[i]+(x-l)*w[i+1])/(h-l)
            end=h.min(shift)
            caps(l,end,W[i],evalat(W,end),n)
            x=(l/shift).sqrt();y=A(1) if h>shift else (h/shift).sqrt()
            for u,wt in quadrature:
                v=((x+y+(y-x)*u)/2)**2
                s=evalat(W,shift*v)
                result+=wt*(y-x)*v*(s*s-2*evalat(H,shift*v))
            if h>shift:break
        assert result.is_finite() and result>0
        return result
    def grid(a,b,l,h,c,d=0):
        p=a*a+4*l*l
        if p>1:return 1
        loss=(1-A(p).sqrt())**2/4
        t=c*(1+a)+c*c*l*l
        base=((1+a)/2)**2
        if (t>r(565,1000) or loss<r(435,1000)*l*l) and ((r(941,1000)**2-t)*h*h<(1-r(941,1000)**2)*base or loss<(1-r(941,1000)**2)*(base+l*l)):return 1
        assert d<25
        if b-a>h-l:
            m=(a+b)/2
            return 1+grid(a,m,l,h,c,d+1)+grid(m,b,l,h,c,d+1)
        m=(l+h)/2
        return 1+grid(a,b,l,m,c,d+1)+grid(a,b,m,h,c,d+1)
    lines=[list(map(int,l.split())) for l in open('weights/witness.txt')]
    end=0;cells=0;nodes=0;floor=A(1)
    for (lo,hi),block in groupby(lines,key=lambda w:w[:2]):
        assert end==lo<hi
        end=hi;cells+=1;left=Q(0)
        a,b=Q(lo,10000),Q(hi,10000)
        for _,_,i,J,N,T in block:
            j=Q(J,10**6)
            assert j>left and 0<=i<6
            c=price(a,b,packs[i],j,r(N,100),r(T,10**6))
            nodes+=grid(a,b,left,j,c)
            left=j
        assert a*a+4*j*j>=1 and c>r(328,1000)
        floor=floor.min(c)
        if lo==0 or hi==10000:print(lo,hi,c.str(18))
    assert end==10000 and cells==106 and len(lines)==589
    print(cells,'strips',len(lines),'witnesses',nodes,'nodes min last c',floor.str(18))
    for k,c in [(2,529),(200,500),(600,485),(1800,447),(3000,419),(4200,395),(5400,375),(6600,358),(7800,343),(9000,336),(10000,328)]:
        l=Q(c,1000)
        assert l<=Q(3695,10000) or l*(1+Q(k,10000))+l*l/4<Q(64015,100000)
for bit in (256,512):
    ctx.prec=bit
    verify()
    print('legacy independent PASS',bit)
