if not __debug__: raise SystemExit(90)
# Exact linearised equations of R - 2 Lam + c3 C^3 + ct3 *C C C on a general Siklos wave  g = s^-2 (2 du dv + H(u,x,y) du^2 + dx^2 + dy^2), s = 1 + kap*y, Lam = -3 kap^2, H_xx + H_yy - (2 kap/s) H_y = 0.
# Coefficients: Q[kap, s, 1/s, c3, ct3, jets of H].  Operators: normal ordered in d_u, d_x, d_y; p = d_v.  Light-cone gauge h_va = 0.  kap = 0 is the flat pp-wave.
import sys,os; from flint import fmpq as Q; from math import comb; from itertools import product
W,J=5,16; NV=3+W*2*J; SH=8*NV; MASK=(1<<SH)-1; vb=lambda i:1<<(8*i); KAP,G1,G2=vb(0),vb(1),vb(2); hv=lambda w,b,j:3+(w*2+b)*J+j; S1=1<<SH
FLAT=bool(os.environ.get('FLAT')); STAT=bool(os.environ.get('STATIC')); PAR=os.environ.get('PAR','both')     # options: kap = 0; H independent of u; only one parity
if FLAT: S1=0
kp=lambda n,c,sn=0:{} if FLAT else {n*KAP+sn*S1:Q(c)}
CUP=lambda i:({G1:Q(1)} if i==1 else {G2:Q(1)}) if PAR=='both' or PAR==str(i) else {}
def pa(f,g,c=1):
    r=dict(f)
    for k,v in g.items():
        x=r.get(k,0)+c*v
        if x==0: r.pop(k,None)
        else: r[k]=x
    return r
def pm(f,g):
    if len(f)>len(g): f,g=g,f
    r={}
    for a,x in f.items():
        for b,y in g.items(): k=a+b; r[k]=r.get(k,0)+x*y
    return {k:v for k,v in r.items() if v!=0}
con=lambda c:{0:Q(c)} if c else {}
def Hj(w,ax,j):                                                    # jet d_u^w d_x^ax d_y^j H reduced with the Einstein equation
    if ax<2: return {vb(hv(w,ax,j)):Q(1)}
    r=pa({},Hj(w,ax-2,j+2),-1)                                     # H_xx = -H_yy + 2 kap/s H_y ; d_y^j(1/s F) = sum binom (-kap)^i i! s^(-1-i) F^(j-i)
    f=1
    for i in range(j+1):
        if i: f*=i
        r=pa(r,pm(kp(i+1,2*comb(j,i)*f*(-1)**i,-(1+i)),Hj(w,ax-2,j-i+1)))
    return r
CD={}
def der(f,ax):                                                     # ax: 0=u,1=v,2=x,3=y
    if ax==1 or (ax==0 and STAT): return {}
    r={}
    for k,v in f.items():
        if ax==3:
            n=k>>SH
            if n: q=k-S1+KAP; r[q]=r.get(q,0)+n*v
        m=(k&MASK)>>24; i=3
        while m:
            e=m&255
            if e:
                if (i,ax) not in CD:
                    q=i-3; j=q%J; b=(q//J)%2; w=q//J//2; CD[i,ax]=Hj(w+1,b,j) if ax==0 else Hj(w,b+1,j) if ax==2 else Hj(w,b,j+1)
                for kk,vv in CD[i,ax].items(): q=k-vb(i)+kk; r[q]=r.get(q,0)+e*v*vv
            m>>=8; i+=1
    return {k:v for k,v in r.items() if v!=0}
# first-order objects: dict (gen,au,ax,ay,pp) -> poly
def fa(A,B,c=1):
    r=dict(A)
    for k,f in B.items():
        x=pa(r.get(k,{}),f,c)
        if x: r[k]=x
        else: r.pop(k,None)
    return r
def fm(f,A): 
    if not f: return {}
    return {k:x for k,x in ((k,pm(f,g)) for k,g in A.items()) if x}
def fd(A,ax):
    if ax==1: return {(g,a,b,c,p+1):f for (g,a,b,c,p),f in A.items()}
    r={}
    for (g,a,b,c,p),f in A.items():
        k=(g,a+(ax==0),b+(ax==2),c+(ax==3),p); r=fa(r,{k:f}); d=der(f,ax)
        if d: r=fa(r,{(g,a,b,c,p):d})
    return r
def comp(op,A):                                                    # op = {(au,ax,ay,pp):poly} acting on first-order object A
    r={}; cache={(0,0,0):A}
    def D(k):
        if k not in cache:
            i=next(i for i in (0,1,2) if k[i]); kk=tuple(x-(j==i) for j,x in enumerate(k)); cache[k]=fd(D(kk),(0,2,3)[i])
        return cache[k]
    for (a,b,c,p),f in op.items(): r=fa(r,{(g,x,y,z,q+p):h for (g,x,y,z,q),h in fm(f,D((a,b,c))).items()})
    return r
R=range(4); H=Hj(0,0,0); s=lambda n:{n*S1:Q(1)}
gl=[[{} for _ in R] for _ in R]; gu=[[{} for _ in R] for _ in R]
gl[0][1]=gl[1][0]=gl[2][2]=gl[3][3]=s(-2); gl[0][0]=pm(s(-2),H); gu[0][1]=gu[1][0]=gu[2][2]=gu[3][3]=s(2); gu[1][1]=pm({2*S1:Q(-1)},H)
def psum(it):
    r={}
    for x in it: r=pa(r,x)
    return r
def fsum(it):
    r={}
    for x in it: r=fa(r,x)
    return r
dg=[[[der(gl[a][b],c) for c in R] for b in R] for a in R]
Gam=[[[psum(pm(gu[a][d],{k:v/2 for k,v in pa(pa(dg[d][b][c],dg[d][c][b]),dg[b][c][d],-1).items()}) for d in R if gu[a][d]) for c in R] for b in R] for a in R]
def bR(a,b,c,d):                                                   # R^a_bcd
    r=pa(der(Gam[a][d][b],c),der(Gam[a][c][b],d),-1)
    for e in R: r=pa(pa(r,pm(Gam[a][c][e],Gam[e][d][b])),pm(Gam[a][d][e],Gam[e][c][b]),-1)
    return r
Ru=[[[[bR(a,b,c,d) for d in R] for c in R] for b in R] for a in R]; Rl=[[[[psum(pm(gl[a][e],Ru[e][b][c][d]) for e in R if gl[a][e]) for d in R] for c in R] for b in R] for a in R]
LAM3=kp(2,-1)                                                 # Lam/3
mx=lambda a,b,c,d:pa(pm(gl[a][c],gl[b][d]),pm(gl[a][d],gl[b][c]),-1)
Cl=[[[[pa(Rl[a][b][c][d],pm(LAM3,mx(a,b,c,d)),-1) for d in R] for c in R] for b in R] for a in R]
assert all(not psum(pm(gu[a][c],Cl[a][b][c][d]) for a in R for c in R) for b in R for d in R); print('background Einstein with Lam = -3 kap^2: True')
up2=lambda T:[[[[psum(pm(pm(gu[c][e],gu[d][f]),T[a][b][e][f]) for e in R for f in R if gu[c][e] and gu[d][f]) for d in R] for c in R] for b in R] for a in R]
Cm=up2(Cl)                                                         # C_ab^cd
def cov(T,rank):                                                   # covariant derivative of first-order tensor with lower indices, T: dict index->first-order object; result index (e,)+I
    O={}
    for e in R:
        for I in product(R,repeat=rank):
            x=fd(T[I],e) if T.get(I) else {}
            for n in range(rank):
                for f in R:
                    q=I[:n]+(f,)+I[n+1:]
                    if Gam[f][e][I[n]] and T.get(q): x=fa(x,fm(Gam[f][e][I[n]],T[q]),-1)
            if x: O[(e,)+I]=x
    return O
# gens: 0=uu 1=ux 2=uy 3=t(trace) 4=a 5=b ; h_ij = s^-2 * hat h_ij
gen=lambda g,c=1,n=-2:{(g,0,0,0,0):{n*S1:Q(c)}}
h={(0,0):gen(0),(0,2):gen(1),(2,0):gen(1),(0,3):gen(2),(3,0):gen(2),(2,2):fa(gen(4),gen(3,Q(1,2))),(3,3):fa(gen(4,-1),gen(3,Q(1,2))),(2,3):gen(5),(3,2):gen(5)}
Dh=cov(h,2); DDh=cov(Dh,3); gt=lambda T,I:T.get(I,{})             # DDh[c,e,a,b]=D_c D_e h_ab
# delta R_abcd (lower) = 1/2 (D_c D_b h_ad + D_d D_a h_bc - D_c D_a h_bd - D_d D_b h_ac) + 1/2 (R_ab c^e.. ) ; use delta R^a_bcd = D_c dG^a_db - D_d dG^a_cb with dG_a,bc = (D_b h_ac + D_c h_ab - D_a h_bc)/2
half=Q(1,2)
def dRm(a,b,c,d):                                                  # g_ae delta R^e_bcd
    x={}
    for sg,(p,q) in ((half,(c,d)),(-half,(d,c))): x=fa(x,gt(DDh,(p,q,a,b)),sg); x=fa(x,gt(DDh,(p,b,a,q)),sg); x=fa(x,gt(DDh,(p,a,q,b)),-sg)
    return x
dR={I:dRm(*I) for I in product(R,repeat=4)}
dRic={(b,d):fsum(fm(gu[a][c],dR[a,b,c,d]) for a in R for c in R if gu[a][c]) for b in R for d in R}
E0={(a,b):fa(dRic[a,b],fm(kp(2,3),gt(h,(a,b)))) for a in R for b in R}      # delta(R_ab - Lam g_ab)
# delta C^a_bcd g_ae = dR - Lam/3 delta(delta^a_c g_bd - ..) - Ricci-perturbation part
rb=E0; rtr=fsum(fm(gu[a][b],rb[a,b]) for a in R for b in R if gu[a][b])
def dC(a,b,c,d):                                                   # delta of g_ae C^e_bcd with E0 = delta(Ric - Lam g)
    x=dict(dR[a,b,c,d]); x=fa(x,fm(pm(LAM3,gl[a][c]),gt(h,(b,d))),-1); x=fa(x,fm(pm(LAM3,gl[a][d]),gt(h,(b,c))))
    for sg,g,(m,n) in ((-half,gl[a][c],(b,d)),(half,gl[a][d],(b,c)),(half,gl[b][c],(a,d)),(-half,gl[b][d],(a,c))): x=fa(x,fm(g,rb[m,n]),sg)
    return fa(x,fm(mx(a,b,c,d),rtr),Q(1,6))
dCl={I:dC(*I) for I in product(R,repeat=4)}                        # = g_ae delta(C^e_bcd)
# delta(C_ab^cd) lowered with the background metric: raise b.. : C_ab^cd = g_be.. ; use C^ab_cd = g^be C^a_ecd  => delta = g^be dC^a_ecd - h^be C^a_ecd
hu={(a,b):fsum(fm(pm(gu[a][c],gu[b][d]),gt(h,(c,d))) for c in R for d in R if gu[a][c] and gu[b][d]) for a in R for b in R}
def dMl(a,b,c,d): return fa(dCl[a,b,c,d],fsum(fm(psum(pm(gl[b][f],Cm_a[a][e][c][d]) for f in R if f==ff) ,hu[ff,e]) for e in R for ff in R if gl[b][ff] and Cl[a][e][c][d]),-1)
Cm_a=Cl
M1={I:dMl(*I) for I in product(R,repeat=4)}
print('delta C^ab_cd antisymmetric:',not [I for I in M1 if fa(M1[I],M1[I[1],I[0],I[2],I[3]]) or fa(M1[I],M1[I[0],I[1],I[3],I[2]])])
print('traceless:',all(not fsum(fm(gu[a][c],M1[a,b,c,d]) for a in R for c in R if gu[a][c]) for b in R for d in R))
def star(X):                                                       # *X_abcd = 1/2 eps_ab^ef X_efcd, eps_uvxy = s^-4
    def ep(I):
        x=1
        for i in R:
            for j in range(i): x*=(I[i]>I[j])-(I[i]<I[j])
        return x
    eu={}                                                          # eps_ab^ef = eps_abmn g^me g^nf
    for a,b,m,n in product(R,repeat=4):
        q=ep((a,b,m,n))
        if q:
            for e in R:
                for f in R:
                    if gu[m][e] and gu[n][f]: eu[a,b,e,f]=pa(eu.get((a,b,e,f),{}),pm({-4*S1:Q(q)/2},pm(gu[m][e],gu[n][f])))
    O={}
    for (a,b,e,f),v in eu.items():
        for c in R:
            for d in R:
                if v and X.get((e,f,c,d)): O[a,b,c,d]=fa(O.get((a,b,c,d),{}),fm(v,X[e,f,c,d]))
    return O
ss=star(star(M1)); print('** = -1:',all(not fa(gt(ss,I),M1[I]) for I in M1))
def dP(X):                                                         # 3 * Weyl projection of X.C + C.X
    Y={}
    for a,b,c,d in product(R,repeat=4):
        x={}
        for e in R:
            for f in R:
                if Cm[a][b][e][f]: x=fa(x,fm(Cm[a][b][e][f],gt(X,(e,f,c,d))))
                if Cm[c][d][e][f]: x=fa(x,fm(Cm[c][d][e][f],gt(X,(a,b,e,f))))
        Y[a,b,c,d]=x
    Y={(a,b,c,d):fa(fa(fa(Y[a,b,c,d],Y[a,b,c,d],-Q(1,3)),Y[a,c,d,b],-Q(1,3)),Y[a,d,b,c],-Q(1,3)) for a,b,c,d in Y}
    ric={(b,d):fsum(fm(gu[a][c],Y[a,b,c,d]) for a in R for c in R if gu[a][c]) for b in R for d in R}; tr=fsum(fm(gu[a][b],ric[a,b]) for a in R for b in R if gu[a][b])
    for a,b,c,d in Y:
        x=Y[a,b,c,d]
        for sg,g,I in ((-half,gl[a][c],(b,d)),(half,gl[a][d],(b,c)),(half,gl[b][c],(a,d)),(-half,gl[b][d],(a,c))): x=fa(x,fm(g,ric[I]),sg)
        Y[a,b,c,d]=fm(con(3),fa(x,fm(mx(a,b,c,d),tr),Q(1,6)))
    return Y
P1={I:fa(fm(CUP(1),x),fm(CUP(2),y)) for (I,x),y in zip(dP(M1).items(),dP(star(M1)).values())}
print('delta P traceless:',all(not fsum(fm(gu[a][c],P1[a,b,c,d]) for a in R for c in R if gu[a][c]) for b in R for d in R))
Rm=up2(Rl)
DP=cov(P1,4); Dv={(a,d,b):fsum(fm(gu[c][e],gt(DP,(e,a,c,d,b))) for c in R for e in R if gu[c][e]) for a in R for d in R for b in R}   # D^c P_acdb
DD=cov(Dv,3)
T1={}
for a in R:
    for b in R:
        x=fm(con(-2),fsum(fm(gu[d][e],gt(DD,(e,a,d,b))) for d in R for e in R if gu[d][e]))         # -2 D^d D^c P_acdb
        # P_a^{cde} R_bcde : R_b^c.. raise c,d,e on R
        for c,d,e in product(R,repeat=3):
            f=psum(pm(gu[c][m],Rm[b][m][d][e]) for m in R if gu[c][m])
            if f: x=fa(x,fm(f,P1[a,c,d,e]))
        T1[a,b]=x

import os
TA,TB=(Q(-6),Q(1,2)) if os.environ.get('TUNED') else (Q(0),Q(0))
if TA:                                                             # add  a S.S.D + b r C.D  (D = c3 C + ct3 *C) through the exact adjoints of the linearised Einstein operator
    def LinE(hh):                                                  # delta(R_ab - Lam g_ab) for an arbitrary first-order symmetric tensor
        DDx=cov(cov(hh,2),3); O={}
        for b in R:
            for d in R:
                x=fm(kp(2,3),gt(hh,(b,d)))
                for a in R:
                    for c in R:
                        if gu[a][c]:
                            for sg,(p,q) in ((half,(c,d)),(-half,(d,c))):
                                for sg2,I in ((1,(p,q,a,b)),(1,(p,b,a,q)),(-1,(p,a,q,b))): x=fa(x,fm(gu[a][c],gt(DDx,I)),sg*sg2)
                O[b,d]=x
        return O
    trc=lambda X:fsum(fm(gu[a][b],gt(X,(a,b))) for a in R for b in R if gu[a][b])
    def GG(X): L=LinE(X); t=trc(L); return {(a,b):fa(L[a,b],fm(gl[a][b],t),-half) for a in R for b in R}
    chk=LinE(h); assert all(not fa(chk[I],E0[I],-1) for I in E0)
    one4={(0,0,0,0,0):con(1)}; C1={I:{(0,0,0,0,0):Cl[I[0]][I[1]][I[2]][I[3]]} if Cl[I[0]][I[1]][I[2]][I[3]] else {} for I in product(R,repeat=4)}; sC=star(C1)
    Dl={I:pa(pm(CUP(1),C1[I].get((0,0,0,0,0),{})),pm(CUP(2),gt(sC,I).get((0,0,0,0,0),{}))) for I in C1}
    Lup={(c,d):fsum(fm(pm(gu[c][m],gu[d][n]),E0[m,n]) for m in R for n in R if gu[c][m] and gu[d][n]) for c in R for d in R}
    Y1={(a,b):fsum(fm(Dl[a,c,b,d],Lup[c,d]) for c in R for d in R if Dl[a,c,b,d]) for a in R for b in R}; print('D.L traceless:',not trc(Y1)); GY=GG(Y1)
    Dup=up2([[[[Dl[a,b,c,d] for d in R] for c in R] for b in R] for a in R]); Mix=lambda I:fsum(fm(pm(gu[I[0]][m],gu[I[1]][n]),M1[m,n,I[2],I[3]]) for m in R for n in R if gu[I[0]][m] and gu[I[1]][n])
    q1=fsum(fm(Dup[a][b][c][d],Mix((a,b,c,d))) for a in R for b in R for c in R for d in R if Dup[a][b][c][d]); rr=rtr
    Gq=GG({(a,b):fm(gl[a][b],q1) for a in R for b in R}); Pq={I:fm(f,rr) for I,f in Dl.items()}
    DPq=cov(Pq,4); Dvq={(a,d,b):fsum(fm(gu[c][e],gt(DPq,(e,a,c,d,b))) for c in R for e in R if gu[c][e]) for a in R for d in R for b in R}; DDq=cov(Dvq,3)
    for a in R:
        for b in R:
            x=fm(con(-2),fsum(fm(gu[d][e],gt(DDq,(e,a,d,b))) for d in R for e in R if gu[d][e]))
            for c,d,e in product(R,repeat=3):
                f=psum(pm(gu[c][m],Rm[b][m][d][e]) for m in R if gu[c][m])
                if f: x=fa(x,fm(f,gt(Pq,(a,c,d,e))))
            T1[a,b]=fa(fa(T1[a,b],GY[a,b],-2*TA),fa(Gq[a,b],x),2*TB)
print('order of the cubic stress in the perturbation (d_v counts):',max(sum(k[1:]) for X in T1.values() for k in X))
print('T symmetric:',all(not fa(T1[a,b],T1[b,a],-1) for a in R for b in R))
dT=cov(T1,2); print('T conserved:',all(not fsum(fm(gu[a][e],gt(dT,(e,a,b))) for a in R for e in R if gu[a][e]) for b in R))
tT=fsum(fm(gu[a][b],T1[a,b]) for a in R for b in R if gu[a][b]); E1={(a,b):fa(T1[a,b],fm(gl[a][b],tT),-half) for a in R for b in R}
# --- elimination, orders c^0,c^1,c^2
eqs={'vv':(1,1),'vx':(1,2),'vy':(1,3),'uv':(0,1),'xy':(2,3),'uu':(0,0),'ux':(0,2),'uy':(0,3),'xx':(2,2),'yy':(3,3)}
EQ={n:[E0[I],E1[I],{}] for n,I in eqs.items()}; EQ['a']=[fa(x,y,-1) for x,y in zip(EQ['xx'],EQ['yy'])]
split=lambda A,g:({k[1:]:f for k,f in A.items() if k[0]==g},{k:f for k,f in A.items() if k[0]!=g})
def subst(E,g,rule):
    out=[{},{},{}]
    for n in range(3):
        op,rest=split(E[n],g); out[n]=fa(out[n],rest)
        if op:
            for m in range(3-n):
                if rule[m]: out[n+m]=fa(out[n+m],comp(op,rule[m]))
    return out
def solve(E,g):
    op,_=split(E[0],g); assert len(op)==1,(g,[k for k in op]); (k,f),=op.items(); assert k[:3]==(0,0,0) and len(f)==1; (mk,mv),=f.items(); assert mk&MASK==0
    ns=[{(q[0],q[1],q[2],q[3],q[4]-k[3]):pm({-mk:-1/mv},v) for q,v in E[n].items()} for n in range(3)]
    ns[0]={q:v for q,v in ns[0].items() if q[0]!=g}
    rule=[ns[0],{},{}]
    for _ in range(3): rule=subst(ns,g,rule)
    assert all(q[0]!=g for r in rule for q in r); return rule
rules=[]
for n,g in (('vv',3),('vx',1),('vy',2),('uv',0)):
    rl=solve(EQ[n],g); EQ={m:subst(E,g,rl) for m,E in EQ.items()}
print('constraints solved through order c^2')
# --- evolution form: G + c V1 + c^2 V2 with no d_u in V; psi=(a,b)
def norm(E,g):                                                     # coefficient of d_u on generator g at order 0
    c=[(k,f) for k,f in E[0].items() if k[0]==g and k[1]==1]; assert len(c)==1; (k,f),=c; (mk,mv),=f.items(); return [{(q[0],q[1],q[2],q[3],q[4]-k[4]):pm({-mk:1/mv},v) for q,v in X.items()} for X in E]
A=norm(EQ['a'],4); B=norm(EQ['xy'],5)
Gop={k[1:]:f for k,f in A[0].items()}; assert Gop=={k[1:]:f for k,f in B[0].items()} and all(k[0]==4 for k in A[0]) and all(k[0]==5 for k in B[0]); rest={k:pa({},f,-1) for k,f in Gop.items() if k[0]==0}
def noU(X):                                                        # X = Qt.G + Rm : returns Rm, Qt
    Qt={}
    while True:
        hi=[k for k in X if k[1]>0]
        if not hi: return X,Qt
        n=max(k[1] for k in hi); new={k:f for k,f in X.items() if k[1]<n}
        for k,f in X.items():
            if k[1]==n: q=(k[0],n-1,k[2],k[3],k[4]); Qt=fa(Qt,{q:f}); new=fa(new,comp({q[1:]:f},{(k[0],)+kk:ff for kk,ff in rest.items()}))
        X=new
def red(E): 
    V1,Q1=noU(E[1]); return V1,Q1,E[2]
VA,QA,A2=red(A); VB,QB,B2=red(B)
def appl(Qt,V):                                                    # Qt (row) composed with matrix V=(row a,row b)
    r={}
    for g,X in ((4,V[0]),(5,V[1])):
        op={k[1:]:f for k,f in Qt.items() if k[0]==g}
        if op: r=fa(r,comp(op,X))
    return r
# (G + cE1 + c2E2)psi, E1=Q1.G+V1 ; G psi = -cV1 psi + .. => E1 psi = V1 psi - c Q1 V1 psi
V2A,_=noU(fa(A2,appl(QA,(VA,VB)),-1)); V2B,_=noU(fa(B2,appl(QB,(VA,VB)),-1))
nm=lambda i:'kap' if i==0 else 'c3' if i==1 else 'ct3' if i==2 else 'H'+'u'*((i-3)//J//2)+'x'*(((i-3)//J)%2)+(f'y{(i-3)%J}' if (i-3)%J else '')
def ps(f):
    o=[]
    for k,v in sorted(f.items(),key=lambda t:t[0]&MASK):
        n=k>>SH; m=k&MASK; i=0; t=[str(v)]
        if n: t.append(f's^{n}')
        while m:
            e=m&255
            if e: t.append(nm(i)+(f'^{e}' if e>1 else ''))
            m>>=8; i+=1
        o.append('*'.join(t))
    return ' + '.join(o)
def show(name,V,lim=None):
    print(f'--- {name}: {len(V)} operator monomials')
    for k,f in sorted(V.items(),key=lambda t:(-t[0][4],t[0])):
        if lim is None or lim(k): print(f"  [{'ab'[k[0]-4]}] dx^{k[2]} dy^{k[3]} p^{k[4]}: {ps(f)[:600]}")
print('G ='); [print('  du^%d dx^%d dy^%d p^%d: %s'%(k+(ps(f),))) for k,f in sorted(Gop.items())]
show('V1 row a',VA); show('V1 row b',VB)
mp=max(k[4] for k in V2A); print('V2 top power of p:',mp,' powers:',sorted({k[4] for k in V2A})); show('V2 row a, top p',V2A,lambda k:k[4]>=mp-1); show('V2 row b, top p',V2B,lambda k:k[4]>=mp-1)
# remaining equations follow
if len(sys.argv)>1:
    for n in ('uu','ux','uy','xx'):
        residual0,q1=noU(EQ[n][0]); x1=fa(EQ[n][1],appl(q1,(VA,VB)),-1); r2,q2=noU(x1); print('equation',n,'follows at order 0:',not residual0,' at order c:',not r2,flush=True)
import pickle; pickle.dump((VA,VB,V2A,V2B,Gop),open('sik.pkl','wb'))
