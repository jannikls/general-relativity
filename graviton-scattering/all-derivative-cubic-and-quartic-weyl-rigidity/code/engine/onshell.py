if not __debug__: raise SystemExit(90)
# On-shell restriction of local invariants nabla^{2r} C^m, exact over Q.  Vector index = spinor pair, metric eps*eps.  Psi leg: F = l l eps~, C = F F ; Psibar leg: conjugate; derivative on leg i = l_i l~_i.
# A complete contraction = random perfect matching of all indices = product of loops tr(F..F) and chains k.F..F.k ; Bose symmetrised over all legs of the background + perturbation.
import random, sys, itertools, functools; from flint import fmpq as Q, fmpq_mat as M
random.seed(5); R2=range(2); e=[[0,1],[-1,0]]; rq=lambda n=7:Q(random.randint(1,n)*random.choice((-1,1)),random.randint(1,4)); sp=lambda:[rq(),rq()]
br=lambda a,b:a[0]*b[1]-a[1]*b[0]
gi=M(4,4,[Q(e[a//2][b//2]*e[a%2][b%2]) for a in range(4) for b in range(4)]).inv()
class Leg:
    def __init__(s,l,lt,h):                                        # h=-1: Psi (l^4), h=+1: Psibar
        s.l,s.lt,s.h=l,lt,h; s.k=M(1,4,[l[a//2]*lt[a%2] for a in range(4)])
        s.F=M(4,4,[(l[a//2]*l[b//2]*e[a%2][b%2] if h<0 else lt[a%2]*lt[b%2]*e[a//2][b//2]) for a in range(4) for b in range(4)])
def matching(m,r):                                                 # ports: (factor, 'F0'|'F1', side) or (factor,'k',j)
    der=[random.randrange(m) for _ in range(2*r)]; P=[(f,x,s) for f in range(m) for x in 'FG' for s in R2]+[(f,'k',j) for j,f in enumerate(der)]
    bias=random.random()<0.7                                       # mostly: derivatives contracted with derivatives, field strengths with field strengths
    while True:
        random.shuffle(P)
        if bias: P.sort(key=lambda p:p[1]=='k')
        pr=[(P[i],P[i+1]) for i in range(0,len(P),2)]
        if all(not(a[1] in 'FG' and a[:2]==b[:2]) for a,b in pr): return pr
def value(pr,legs):                                                # legs[f] = leg placed on factor f
    nb={}; 
    for a,b in pr: nb[a]=b; nb[b]=a
    seen=set(); val=Q(1)
    def walk(p):                                                   # p = port through which the chain leaves a node; returns matrix product up to the next open end or loop closure
        X=gi; q=nb[p]; path=[]
        while q[1]!='k':
            f,x,s=q
            if (f,x) in seen: return X,None
            seen.add((f,x)); Fm=legs[f].F; X=X*(Fm if s==0 else Fm.transpose())*gi; q=nb[(f,x,1-s)]
        return X,q
    for p in [p for p in nb if p[1]=='k']:
        if p in seen: continue
        seen.add(p); X,q=walk(p); seen.add(q); val*=(legs[p[0]].k*X*legs[q[0]].k.transpose())[0,0]
        if val==0: return val
    for p in sorted(p for p in nb if p[1]!='k'):
        f,x,s=p
        if (f,x) in seen or s==0: continue
        seen.add((f,x)); X=gi; q=nb[p]
        while (q[0],q[1])!=(f,x): Fm=legs[q[0]].F; seen.add((q[0],q[1])); X=X*(Fm if q[2]==0 else Fm.transpose())*gi; q=nb[(q[0],q[1],1-q[2])]
        Y=X*legs[f].F; val*=sum((Y[i,i] for i in range(4)),Q(0))
    return val
bose=lambda pr,legs:sum((value(pr,[legs[i] for i in s]) for s in itertools.permutations(range(len(legs)))),Q(0))
def close(l1,l2,soft):                                             # solve l1 l1~ + l2 l2~ = -Q
    q=[[sum((x.l[a]*x.lt[b] for x in soft),Q(0)) for b in R2] for a in R2]; d=br(l1,l2)
    return [-(q[0][b]*l2[1]-q[1][b]*l2[0])/d for b in R2],[-(l1[0]*q[1][b]-l1[1]*q[0][b])/d for b in R2]
def kin(h1,h2,soft,l1=None,l2=None):
    l1,l2=l1 or sp(),l2 or sp(); a,b=close(l1,l2,soft); L=[Leg(l1,a,h1),Leg(l2,b,h2)]+soft; assert sum((x.k for x in L[1:]),L[0].k)==M(1,4,[0]*4); return L
s_=lambda a,b:br(a.l,b.l)*br(a.lt,b.lt)
o,i_=[Q(1),Q(0)],[Q(0),Q(1)]; sc=lambda c,v:[c*x for x in v]
wF=lambda:Leg(o,sc(rq(),i_),-1); wFb=lambda:Leg(sc(rq(),i_),o,1)      # static waves on ONE pp-wave: H = F(z)+Fb(zb)
wFu=lambda:Leg(o,sp(),-1); wG=lambda:Leg(sp(),sp(),-1)                # u-dependent F-type wave on the same pp-wave ; crossing wave
def table(m,r,kins,nm): return [[bose(p,L) for L in kins] for p in [matching(m,r) for _ in range(nm)]]
rk=lambda T:M(len(T),len(T[0]),[x for t in T for x in t]).rank()
def inspan(T,cols): return rk(T+cols)==rk(cols)
part=sys.argv[1]
if part=='cubic':                                                  # three on-shell legs: both kinematic branches, all helicities
    for r in range(4):
        out={}
        for hel in ((-1,-1,-1),(-1,-1,1),(-1,1,1),(1,1,1)):
            for branch in 'lr':
                a,b=sp(),sp(); mu=sp(); c,d=rq(),rq(); X=[a,b,[-(c*x+d*y) for x,y in zip(a,b)]]; Y=[sc(c,mu),sc(d,mu),mu]; L=[Leg(x,y,h) if branch=='l' else Leg(y,x,h) for x,y,h in zip(X,Y,hel)]
                v=[bose(p,L) for p in [matching(3,r) for _ in range(60)]]; out[hel,branch]=sum(x!=0 for x in v)
        print(f'nabla^{2*r} C^3: contractions that survive on shell (of 60), by helicity and branch:',{k:v for k,v in out.items() if v} or 'NONE')
if part=='mixed':                                                  # hard 1(-) 2(+), soft F (-) and Fbar (+) on one static pp-wave
    for r in range(3):
        K=[kin(-1,1,[wF(),wFb()]) for _ in range(7)]; T=table(4,r,K,40); pre=[br(L[0].l,L[2].l)**4*br(L[1].lt,L[3].lt)**4 for L in K]
        s12,s13,s14=[[s_(L[i],L[j]) for L in K] for i,j in ((0,1),(0,2),(0,3))]; assert all(a+b+c==0 for a,b,c in zip(s12,s13,s14))
        B={0:[[p for p in pre]],1:[[p*x for p,x in zip(pre,s13)]],2:[[p*x*x for p,x in zip(pre,s13)],[p*x*y for p,x,y in zip(pre,s12,s14)]]}[r]
        ex=[p*x for p,x in zip(pre,s12)]                           # the form of the C^3 x C^3 term: s_34 = s_12
        print(f'nabla^{2*r} C^4, two hard on one static pp-wave, helicity preserved: rank {rk(T)}, predicted {len(B)}, inside the Bose-symmetric span: {inspan(T,B)}'+(f'; the C^3xC^3 form <13>^4[24]^4 s_34 is independent of it: {rk(T+[ex])==rk(T)+1}' if r==1 else ''),flush=True)
if part=='chiral':                                                 # four Psi legs: one pp-wave (both soft waves have the same l) against two crossing waves
    r=int(sys.argv[2]); Kg=[kin(-1,-1,[wG(),wG()]) for _ in range(4)]; Kp=[kin(-1,-1,[wFu(),wFu()]) for _ in range(4)]; Tg,Tp,n=[],[],0
    while len(Tg)<(14 if r==2 else 6) and n<900:
        p=matching(4,r); n+=1; x=bose(p,Kg[0])
        if x!=0: Tg.append([x]+[bose(p,L) for L in Kg[1:]]); Tp.append([bose(p,L) for L in Kp])
    S=[(i,j) for i in range(9) for j in range(9) if 2*i+3*j==4+r]; f=[]
    for L in Kg:
        s,t,u=s_(L[0],L[1]),s_(L[0],L[2]),s_(L[0],L[3]); a=br(L[0].l,L[1].l)*br(L[2].l,L[3].l); f.append([(a/s)**4*(s*s+t*t+u*u)**i*(s*t*u)**j for i,j in S])
    print(f'nabla^{2*r} Psi^4: {len(Tg)} surviving contractions of {n}; rank on crossing waves {rk(Tg)}, predicted {len(S)}, all in the span of X^4 s2^i s3^j {S}: {inspan(Tg,[list(c) for c in zip(*f)])}; rank on one pp-wave {rk(Tp)}, predicted {sum(j==0 for i,j in S)}',flush=True)
if part=='psi3':                                                   # three Psi, one Psibar: hard (--), soft F and Fbar on one static pp-wave, against crossing waves
    r=int(sys.argv[2]); wB=lambda:Leg(sp(),sp(),1); Kg=[kin(-1,-1,[wG(),wB()]) for _ in range(3)]; Kp=[kin(-1,-1,[wF(),wFb()]) for _ in range(3)]; Tg,Tp,n=[],[],0
    while len(Tg)<4 and n<(700 if r in (2,4) else 250):
        p=matching(4,r); n+=1; x=bose(p,Kg[0])
        if x!=0: Tg.append([x]+[bose(p,L) for L in Kg[1:]]); Tp.append([bose(p,L) for L in Kp])
    print(f'nabla^{2*r} Psi^3 Psibar: {len(Tg)} surviving contractions of {n}; rank on crossing waves {rk(Tg) if Tg else 0}, predicted {sum(2*i+3*j==r-2 for i in range(5) for j in range(5))}; rank on one pp-wave {rk(Tp) if Tp else 0}',flush=True)
if part=='box':                                                    # on-shell quartic coupling of Psi Box^r Psi: Box Psi = 6 Psi_(AB^EF Psi_CD)EF, sum over the three channels
    L=kin(-1,-1,[wG(),wG()]); l=[x.l for x in L]; s,t,u=s_(L[0],L[1]),s_(L[0],L[2]),s_(L[0],L[3]); ok=True; vals=[]
    def N(i,j,k,m):                                                # full contraction of sym(l_i l_i l_j l_j) with l_k l_k l_m l_m, times <ij>^2 <km>^2
        A=(i,i,j,j); B=(k,k,m,m); return br(l[i],l[j])**2*br(l[k],l[m])**2*sum((functools.reduce(lambda x,y:x*y,[br(l[A[q]],l[B[n]]) for n,q in enumerate(p)]) for p in itertools.permutations(range(4))),Q(0))/24
    X=br(l[0],l[1])*br(l[2],l[3])/s
    for r in range(2,13):
        v=s**(r-2)*N(0,1,2,3)+t**(r-2)*N(0,2,1,3)+u**(r-2)*N(0,3,1,2); w=X**4*sum((a**r*(a*a-6*b*c) for a,b,c in ((s,t,u),(t,s,u),(u,s,t))),Q(0))/6; ok&=(v==w); vals.append(v!=0)
    print('Psi Box^r Psi on shell = X^4/6 * sum s^r (s^2 - 6 t u), r = 2..12:',ok,'; non-zero for every r:',all(vals))
if part=='growth':                                                 # hard limit l1 = t a, l2 = t a + b/t, soft waves fixed: power of the hard momentum k ~ t^2
    from math import log2
    def grow(m,r,h1,h2,mk,nm):
        a,b=sp(),sp(); soft=mk(); res=set(); lim=lambda t:kin(h1,h2,soft,sc(t,a),[t*x+y/t for x,y in zip(a,b)])
        n=0
        while n<600 and nm:
            p=matching(m,r); n+=1; v0=bose(p,lim(Q(2)**40))
            if v0!=0: nm-=1; z=bose(p,lim(Q(2)**41))/v0; x=abs(Q(2)**60*z); res.add(round(log2(int(x.p)/int(x.q))-60)/2)
        return sorted(res),n
    for r in range(3): print(f'nabla^{2*r} C^4 growth, F Fbar on one pp-wave, hard (-+):',grow(4,r,-1,1,lambda:[wF(),wFb()],8))
    for r in range(4): print(f'nabla^{2*r} Psi^4 growth, two crossing waves, hard (--):',grow(4,r,-1,-1,lambda:[wG(),wG()],6),flush=True)
if part=='five':                                                   # pure C^5: blind on one pp-wave, visible with growth 4 on crossing waves (same contractions)
    wB=lambda:Leg(sp(),sp(),1); from math import log2
    for nm,h1,h2,one,cr in (('Psi^5 (--)',-1,-1,[wFu(),wFu(),wFu()],[wG(),wG(),wG()]),('Psi^2 Psibar^3 (-+)',-1,1,[wFu(),wFb(),wFb()],[wG(),wB(),wB()]),('Psi^3 Psibar^2 (-+)',-1,1,[wFu(),wFu(),wFb()],[wG(),wG(),wB()])):
        K1=kin(h1,h2,one); a,b=sp(),sp(); lim=lambda t:kin(h1,h2,cr,sc(t,a),[t*x+y/t for x,y in zip(a,b)]); c=n=0; seen=set(); g=set()
        while n<150 and c<4:
            p=matching(5,0); n+=1; v=bose(p,lim(Q(2)**40))
            if v!=0: c+=1; seen.add(bose(p,K1)!=0); x=abs(Q(2)**60*bose(p,lim(Q(2)**41))/v); g.add(round(log2(int(x.p)/int(x.q))-60)/2)
        print(f'C^5 {nm}: {c} non-zero of {n} contractions on crossing waves, growth {sorted(g)}; visible on one pp-wave: {seen}',flush=True)
