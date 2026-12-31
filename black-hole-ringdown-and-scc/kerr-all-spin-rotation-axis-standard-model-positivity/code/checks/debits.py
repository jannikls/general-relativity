"""Separate integration of the three signed loss pairs from archived angular
bounds and rates. No target code imported. Units are nanounits of S C.
Use python-flint. Run in an isolated archive with path to a precision folder.
"""
import math,sys, bisect, itertools
from fractions import Fraction as Q
from pathlib import Path
from flint import ctx,arb as A
if not __debug__: raise SystemExit("checks required")
ctx.prec=288
P=A.pi()
e=A(1).exp()
zero=A(0)
one=A(1)
D=Path(sys.argv[1])
def ball(x):
    return A(x.numerator)/x.denominator if isinstance(x,Q) else A(x)
def read(n):
    return [l.split() for l in (D/(n+'.txt')).read_text().splitlines()]
def point(z):return z.lower()
def up(z):return z.upper()
def lower_sq(z):return point(z.sqrt())
def cut(z):return int(point(z).floor().unique_fmpz())
def intbox(edges,eps=0):
    return ([up(y+eps) for y in edges[1:]],[point(x-eps) for x in edges[:-1]])
def touching(axis,l,h):
    return range(bisect.bisect_left(axis[0],point(l)),bisect.bisect_right(axis[1],up(h)))
def ticks(t):return [A(k)/1000 for k in t]
# Rectangles from the coordinates printed in the raw tables. Store valid
# entries as a rational rate in units of 10^-8. Check empty-box exclusions.
outer=[list(map(int,l)) for l in read('matter')[1:]]
fine=[list(map(int,l)) for l in read('extra')[1:]]
special=[list(map(int,l)) for l in read('weyl')[1:]]
assert [len(x) for x in [outer,fine,special]]==[5005,143,3850]
grids=[sorted({row[i] for row in outer}|{row[i+1] for row in outer}) for i in [0,2,4]]
assert [len(g) for g in grids]==[36,12,14]
common={};weyl={}
for table,dest in [(outer,common),(fine,common),(special,weyl)]:
    seen=set()
    for r in table:
        k,j,t=[g.index(x) for g,x in zip(grids,r[0:6:2])]
        assert [g[z+1] for g,z in zip(grids,(k,j,t))]==r[1:6:2]
        assert (k,j,t) not in seen;seen.add((k,j,t))
        if table is fine:assert k==0
        if table is special:assert j>0 and t<=10
        if r[6]==99000000:
            # Show the feasible tau range misses this record, independently.
            am=Q(26,100) if table is special else Q(325,1000)
            a=am*Q(r[3],1000); h=Q(r[0],1000)
            assert Q(r[5],1000)<-a/Q(85,100) or (h and Q(r[4],1000)>(Q(35,100)/(16*h**4)+a)/Q(85,100))
        dest[k,j,t]=r[6]*100
for key,v in common.items():weyl[key]=max(v,weyl.get(key,v))
assert min(common[k,0,t] for k in range(35) for t in (3,4,5))>20000000
# Spin-two rates. Strip B at kappa index 0 is never a source of gain.
grav={}
kg=[zero]+[(A(100)**(A(i)/33))/100 for i in range(34)]
gm=ticks([0,17,25,36,50,69,87,109,122,137,154,173,194,218,245])
gt=ticks([*range(-75,406,40),440])
for offset,n in [(0,'rates'),(7,'ratesb')]:
    lines=Path('data/gravity/'+n+'.txt').read_text().splitlines()
    assert len(lines)==3095 and len(gt)==14
    assert all(abs(A(y)-x)<A('1e-14') for x,y in zip(kg,lines[0].split()[2:]))
    for line in lines[1:]:
        i,j,h,v,ht,_=line.split()
        i,j,h=int(i),int(j)+offset,int(h)
        assert 0<=i<34 and offset<=j<offset+7 and 0<=h<13 and (i,j,h) not in grav
        if v=='99':
            assert i and gt[h]>(A(288)/2520/(16*kg[i]**4)+A(24)/37*gm[j+1])*37/35
        grav[i,j,h]=0 if i==0 and offset else int(Q(v)*10**8)-1
assert len(grav)==6188 and min(grav[i,0,h] for i in range(34) for h in range(13))>17000000
print('rates checked',len(grav),len(common),len(special))
gk,gl,gtime=[intbox(x,A('1e-14')) for x in (kg,gm,gt)]
mk,mL,mt=[intbox(ticks(g)) for g in grids]
def energy(s):
    if s==2:
        first=[8.3*1.09**k for k in range(15)]
        E=list(map(A,first+[first[-1]*1.16**(1.5*k) for k in range(1,34)]))
        M=[z**(A(2)/3) for z in E]
        J=[touching(gl,one/b,one/a) for a,b in zip(M,M[1:])]
        ir=[A(6*1.12**i) for i in range(60)]
        assert E[-1]>43000 and ir[-1]>4800
    else:
        mm=[];J=[]
        for j in range(len(grids[1])-2,-1,-1):
            lo,hi=grids[1][j:j+2]
            x,y=Q(1000,hi),Q(1000,lo) if lo else Q(1600)
            count=math.ceil(math.log(float(y/x),1.09))
            steps=[x]+[Q(float(x)*float(y/x)**(k/count)) for k in range(1,count)]+[y]
            assert all(Q(lo,1000)<=1/v<1/u<=Q(hi,1000) for u,v in zip(steps,steps[1:]))
            mm+=steps[:-1];J+=[(j,)]*count
        M=[ball(x) for x in mm]+[A(1600)]
        E=[x**(A(3)/2) for x in M]
        ir=[A(i) for i in range(1,21)]+[20*(A(6)/5)**i for i in range(1,32)]+[A(6400)]
    assert all(x<y for x,y in zip(ir,ir[1:])) and all(x<y for x,y in zip(E,E[1:]))
    return ir,E,[(E[i],M[i],M[i+1],js) for i,js in enumerate(J)]
spectra={s:energy(s) for s in (.5,1,2)}
modes={k:[list(map(int,r[1:])) for r in read('l'+str(k))] for k in (-2,-1,1,2)}
assert all(len(tab)==600 for tab in modes.values())
exc=[list(map(Q,l)) for l in read('excA0')+read('excB0')]
assert len(exc)==733 and all(x[1]==y[0] for x,y in zip(exc,exc[1:]))
xcut=[r[0] for r in exc]
# The printed gain is not a debit. Only skip the ground level when a
# separate sufficient condition, with a large finite-temperature pad, holds.
radial=read('gain')
def upper_cost(m,L,H,x,y,edges,mass,loss,scale,omit):
    # Reverse cumulative maxima. Abel implemented as successive mass
    # increments, with a fresh initial mass after every candidate prefix.
    v=list(itertools.accumulate(loss[::-1],max))[::-1]
    end=len(v)
    assert end==len(edges)==len(mass)
    while end and v[end-1]==0:end-=1
    def rest(b):
        if b>=end:return zero
        return mass[b]*v[b]+sum(((mass[i]-mass[i-1])*v[i] for i in range(b+1,end)),zero)
    best=up(rest(0))
    if L==0 or m==-2:return best
    if m==2:
        if scale is None or x==0:return best
        l,r=Q(x)/H-Q('1e-8'),Q(y)/L+Q('1e-8')
        if l<xcut[0] or r>exc[-1][1]:return best
        sel=exc[bisect.bisect_right(xcut,l)-1:bisect.bisect_right(xcut,r)]
        spec=list(zip(*(z[2:] for z in sel)))
    else:
        l,r=int(100*x/H),int(100*y/L)
        if r>=600:return best
        spec=list(zip(*modes[int(2*m)][l:r+1]))
    acc=zero
    for j in range(0,len(spec),2):
        if m==2:
            q=ball((min(spec[j])-Q('2.00001'))*L-6*y)
            q=q/ball(y).sqrt() if q>0 else zero
        else:
            q=A(min(spec[j]))/10**8
            if scale is not None:q=q*ball(L)/scale if q>0 else zero
        b=bisect.bisect_left(edges,point(q))
        if b>=end:return min(best,up(acc))
        best=min(best,up(acc+rest(b)))
        if j+1<len(spec) and not (omit and j==0):
            w=max(spec[j+1])
            weight=ball(y*(w+Q('.00001'))) if m==2 else ball(H*w)/200000000
            acc+=weight*v[b]
    return best
def charge(m,L,H,x,y,omit=False):
    a,b,u,v=map(ball,(L,H,x,y));s=abs(m);g=s==2
    infrared,E,bands=spectra[s]
    d=(1-b*b).sqrt().lower(); D=(1-a*a).sqrt().upper()
    mi=A(m)
    # Use endpoint quotients with the sign handled separately.
    lo=point(2*u/(1+D)-mi*(b if m>0 else a)); hi=up(2*v/(1+d)-mi*(a if m>0 else b))
    tl=point(lo/(d if lo<0 else D));th=up(hi/(D if hi<0 else d))
    w=max(zero,tl,-th);z=max(abs(tl),abs(th))
    thermal=up(w/(2*P*w).expm1()) if w>0 else up(1/(2*P))
    if s==.5:
        thermal=min(thermal,up(z/(1+(2*P*w).exp())),up(A('0.045')))
        trace=up(z/(2*(P*w).cosh()))
    else:trace=up(w/(2*(P*w).sinh())) if w>0 else up(1/(2*P))
    pivot=one if g else one/2
    wmin=point(u/(b*b));wmax=up(v/(a*a)) if L else None
    def barrier(q,f,ir):
        c=b*f
        if g:
            q=q+(one/4 if ir else A(9)/4)-c*c-(8*c if m<0 else zero)
            B2=q-8-4*c-(15+(A(12)/37)**2)*f*f/2
            fd=f
        else:
            B2=q-2*mi*mi+min(zero,point(2*mi*c))-(15+b*b)*f*f/2
            fd=f*D
        if not B2>(A(25 if g else 9)/4):return thermal
        B=lower_sq(B2);base=e*fd/(4*B)
        if not (base<1):return thermal
        fac=(2*B+1)/((2*B-1)*P)
        fac=fac*(2*B+3)/(2*(2*B-3)*(1-4/B**2).sqrt()) if g else fac/(1-1/B**2).sqrt()
        return min(thermal,up(fac*(6*P*f+fd+2*B*base.log()).exp()))
    ircost=zero
    if (g and x==0) or (not g and wmin<=pivot):
        top=min(wmax,pivot) if L else pivot
        bounds=[thermal]+[barrier(q,top,True) for q in infrared[:-1]]
        offset=(4*mi*b*top if m>0 else zero)+A('.4732')-(A(15)/4 if g else zero)
        costs=[b*(q+offset)*e/4 for q in infrared]
        ircost=up(upper_cost(m,L,H,x,y,infrared,costs,bounds,None,False)+A('1e-23' if g else '1e-22'))
        if wmax is not None and wmax<pivot:return ircost
    f=max(wmin,pivot) if (x==0 or not g) else wmin
    X=point(P*(4*f+tl))
    assert X>(A('.2') if g else 4) and z<(34 if g else 40)
    dd=point(A(35)/37) if g else d
    root=(v*(one if g else D)).sqrt()
    kmin=point(a/root); kmax=up(1/(f*dd).sqrt())
    rates=grav if g else common if s==1 else weyl
    loss=[thermal]
    for q,r,t,inv in bands:
        kl=lower_sq(kmin*r.sqrt())/2;kh=up((kmax*t.sqrt()).sqrt())/2
        value=zero
        if kl<=1:
            value=thermal
            left=point(tl/(r if tl<0 else t));right=up(th/(r if th>0 else t))
            if left>A(-75 if g else -115)/1000 and right<A('.44') and (not g or one/r<A('.245')):
                ks=touching(gk if g else mk,kl,kh)
                ts=touching(gtime if g else mt,left,right)
                rate=min((rates[idx] for idx in itertools.product(ks,inv,ts)),default=0)
                if 0<rate<9899900000:
                    h=A(rate)/10**8
                    exponent=max(zero,point(X-h*t))
                    value=min(value,up(trace*((-r*h).exp()+(-r*h-2*exponent).exp())/(1-(-2*X).exp())))
        if kh>=1 and value<thermal:
            stop=up(t/(16*dd))
            if wmax is not None:stop=min(stop,wmax)
            if f<=stop:
                # Refine the logarithmic frequency intervals of the comparison.
                c=f
                if g:
                    count=1+int(9*float((stop/f).log()))
                    growth=(stop/f)**(one/(2*count))
                else:growth=(A(115)/100).sqrt()
                while True:
                    end=min(stop,up(c*growth))
                    value=max(value,barrier(q*(c*dd).sqrt(),end,False))
                    if end>=stop or value>=thermal:break
                    assert end>c
                    c=end
        loss.append(value)
    offset=(4*mi*v if m>0 else zero)+A('.4732')*b-(A(7)*a/4 if g else zero)
    mass=[e*(q*(v*D).sqrt()+offset)/4 for q in E]
    assert mass[0]>0
    bulk=upper_cost(m,L,H,x,y,E,mass,loss,(v*D).sqrt(),omit)
    return max(ircost,up(bulk+A('1e-46' if g else '1e-25')))
def geometric(x,y,r):
    while x<y:yield x;x=min(x*r,y)
gp=[Q(0),*geometric(Q(1,50),Q(8,25),Q(11,10)),*[Q(i,100) for i in range(32,150)],*[Q(i,100) for i in range(150,222,2)],*geometric(Q(111,50),30,Q(6,5)),Q(30)]
mp=[Q(k,200) for k in [*range(0,200,2),*range(200,400,5),*range(400,600,20),600,800,1000,1400,2000,3000,4000,5000,6000]]
assert len(mp)==159
def check(i,l,h,s,expected):
    a,b=Q(l),Q(h);B=ball(b)
    factor=10**9*((1+B*B)**3/(1-B*B)).sqrt()/(2*P*P)
    pts=gp if s==2 else mp
    counts=[]
    for m in [s,-s]:
        integ=A('1e-40' if s==2 else '1e-24')
        for j,(x,y) in enumerate(zip(pts,pts[1:])):
            omit=False
            if m==2 and Q('.32')<=x<Q('2.22'):
                row=radial[154*i+j-gp.index(Q('.32'))]
                omit=row[0]!='fail' and Q(row[0])>Q('1e-10')
            integ+=ball(y-x)*charge(m,a,b,x,y,omit)
        counts.append(-cut(-factor*integ))
    print(i,s,*counts,'vs',*expected,flush=True)
    return [int(z)-x for z,x in zip(expected,counts)]
slack=[]
for i,l,h,k,u,v,*_ in read("charges"):
    slack+=check(int(i),l,h,int(k)/2,[u,v])
for i,l,h,k,u,v in read("negative"):
    slack+=check(int(i),l,h,2,[u,v])
print("signed comparisons",len(slack),"smallest spare",min(slack),"largest",max(slack),"adverse",sum(z<0 for z in slack))
assert len(slack)==470 and min(slack)>=0
print("DEBITS_OK")
