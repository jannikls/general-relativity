if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
cases=[(.2963615119721088,.061603543404199775,'A',7),(.3116663704319773,.0530180760586033,'A',5),(.319583606204826,.05002259402484033,'A',4),(.3176294941061793,.05047808210092713,'A',3),(.29651979677696727,.05013474703538316,'B',4),(.3056,.055,'A',6),
       (.3243,.32,'A',0),(.3,.32,'A',0),(.25,.32,'A',0),(.2,.32,'A',0),(.3243,.5,'A',0),(.2,.4,'A',0),(.3243,.32,'A',1),(.3243,.32,'B',0),(.28,.2,'A',2)]
from levf import lev
from flux import kernel
from hpfast import mode
from loss import *
import numpy as np,random
def point(a,u,sec,j):
    c=u/a;w,g=lev(c if sec=='A' else -c);d=math.sqrt(1-a*a)
    E=(w[j]-2)*a/math.sqrt(u*d)
    p=2*a*math.sqrt(u/d)/(1+d)
    eps=a/math.sqrt(u*d)
    t=(2*u/(1+d)-(2 if sec=='A' else -2)*a)/d
    return E,eps,t,p
def price(a,u,sec,E):
    v=band(arb(a),arb(a),arb(u),arb(u*(1+1e-9)),sec=='A',details=True)
    return float(v[bisect.bisect_left(es,E)])
print('bits',ctx.prec)
for a,u,s,j in cases:
    E,eps,t,p=point(a,u,s,j)
    g,D,T=mode((a,2 if s=='A' else -2,j+2,u/a**2))
    K=kernel(eps,t,p,E/2,rho1=2.6 if eps<.5 else 1.4/eps)[0]
    L=price(a,u,s,E)
    print(a,u,s,j,'Gamma',g,'D',D,'GammaD',T,'limit',L,'collocation',K,'difference',abs(D-K),flush=True)
    assert -T<=L and (j!=0 or s!='A' or u<.32 or T>=D-1e-12)
def samples():
    random.seed(1174)
    trials=neg=0;worst=0
    while trials<3409:
        a=random.uniform(.02,.3243);u=math.exp(random.uniform(math.log(.05),math.log(3)))
        s=random.choice('AB')
        if u/a>40: continue
        j=random.randint(1 if s=='A' else 0,7)
        E,eps,t,p=point(a,u,s,j)
        if not (0<E<=150 and eps*E**(1/3)/4<.96):continue
        D=kernel(eps,t,p,E/2,rho1=2.6 if eps<.5 else 1.4/eps)[0]
        if not np.isfinite(D):continue
        L=price(a,u,s,E)
        trials+=1;neg+=int(D<0)
        if -D>L+1e-9:print('DISCREPANCY',a,u,s,j,D,L)
        if D<0:worst=max(worst,-D/L)
    print('random',trials,'negative',neg,'maxRatio',worst)
samples()
# Deterministic check at one interior point of each of the 45 spin cells.
v=[]
for i,(l,r) in enumerate(zip(open('index.txt'),open('gain.txt'))):
    from fractions import Fraction as F
    j,kind,al,ah,ul,uh,g=l.split()
    if int(j)!=len(v) or kind!='0' or r.startswith('fail') or F(ul)<F(4,5):continue
    a=float((F(al)+F(ah))/2);u=float((F(ul)+F(uh))/2)
    E,eps,t,p=point(a,u,'A',0)
    D=kernel(eps,t,p,E/2,rho1=2.6 if eps<.5 else 1.4/eps)[0]
    lo_,hi_=map(float,r.split()[:2])
    assert lo_<=D<=hi_
    v.append(min(D-lo_,hi_-D))
assert len(v)==45
print('ground checks',len(v),'min slack',min(v))
