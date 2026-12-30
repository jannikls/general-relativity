"""Closed forms.  EEEE = Parra-Martinez--Podo Eq.(general); EEBB = new formula.  Both return braces/(4pi) i.e. sphere AVERAGE normalisation;
 L(1,2,3,4) = 1/2 * braces_avg."""
from core import *
import itertools
@lru_cache(None)
def k1(l): return exdiv(D(P*T(l)),P)*fmpq(-4,LL(l)-2)     # linear K (= conformal factor of gamma_AB)
@lru_cache(None)
def sig(i,a):   # source of s for (electric i, magnetic a)
    k=k1(i);return -D(P*k*D(T(a)))+exdiv(T(a)*k*4,P)+T(a)*D(T(i))*8
@lru_cache(None)
def sn(i,a,n): return integ(T(n)*sig(i,a))
def nrange(l1,l2,J): return [n for n in range(2,l1+l2+1) if (n+J)%2==1]
def H2(l1,l2,LJ):
    L1,L2=LL(l1),LL(l2);return T(l1)*T(l2)*((L1-L2)**2-LJ*(L1+L2))*fmpq(4)/(LJ*(LJ-2))
def SJ(l1,l2,LJ):
    L1,L2=fmpq(LL(l1)),fmpq(LL(l2));t1,t2=T(l1),T(l2);h=H2(l1,l2,LJ)
    return D(h)/2+exdiv(-X*h+X*t1*t2*(8*L1/(L2-2)+8*L2/(L1-2)),P)+D(t1)*t2*(6-2*(L1-L2)/LJ+4*L2/(L1-2))+t1*D(t2)*(6+2*(L1-L2)/LJ+4*L1/(L2-2))
def phiJ(l1,l2,LJ,J):
    S=SJ(l1,l2,LJ);u=Z
    for n in nrange(l1,l2,J):
        c=integ(T(n)*S)
        if c!=0: u=u+T(n)*(c/(Nn(n)*(n*(n+1)-LJ)))
    return u
def s_channel(l1,l2,l3,l4,LJ,J):    # polar, EE(12) -> BB(34), incl. contact
    L1,L2,L3,L4=[fmpq(LL(l)) for l in(l1,l2,l3,l4)];t1,t2,t3,t4=[T(l) for l in(l1,l2,l3,l4)];d1,d2,d3,d4=map(D,(t1,t2,t3,t4))
    ph=phiJ(l1,l2,LJ,J);a=H2(l1,l2,LJ)/2;c1,c2=k1(l1),k1(l2)
    R=(d1*t2*(L1-L2-LJ)+t1*d2*(L2-L1-LJ))*2/LJ
    cp=exdiv(X*a*2-ph*4,P)+R
    H=t1*t2*2*(L1+L2-LJ)+P*D(c1)*D(c2)-P*d1*d2*4+X*2*(c1*D(c2)+c2*D(c1))-(c1*d2+c2*d1)*4+c1*c2*2
    c=(X*2*cp-D(ph)*4-a*4+H)/(LJ-2)
    chi=P*d3*d4+exdiv(t3*t4*4,P);tt=t3*t4
    q=(c-a+c1*c2)*chi+a*tt*((L3+L4-LJ)/2)+D(ph)*tt*8+tt*(c1*d2+c2*d1+P*d1*d2)*8+t1*t2*tt*4*(L1+L2-LJ)
    return integ(q)
def reg(f,J,ns):   # value at L_J of a rational function of L with possible removable poles at 0,2
    LJ=fmpq(LL(J))
    if J>=2: return f(LJ)
    npt=len(ns)+11;pts=[fmpq(-3*i-1,7) for i in range(npt)];den=lambda L:L*L*(L-2)*(L-2)*_prod([n*(n+1)-L for n in ns])
    ys=[f(L)*den(L) for L in pts];N=Z
    for i,(xi,yi) in enumerate(zip(pts,ys)):
        b=fmpq_poly([yi])
        for j,xj in enumerate(pts):
            if j!=i: b=b*fmpq_poly([-xj,1])/(xi-xj)
        N=N+b
    assert N.degree()<=len(ns)+7,('interp',N.degree())
    dp=(fmpq_poly([0,1])*fmpq_poly([-2,1]))**2
    for n in ns: dp=dp*fmpq_poly([n*(n+1),-1])
    r=fmpq_poly([-LJ,1])
    while dp(LJ)==0:
        N,q=divmod(N,r);assert q==0,('genuine pole at L_J',LJ);dp=divmod(dp,r)[0]
    return N(LJ)/dp(LJ)
def _prod(l):
    r=fmpq(1)
    for x in l: r=r*x
    return r
class Lg:
    def __init__(S,l,m): S.l=l;S.m=m;S.Y=Yh(l,m)
def PiJ(a,b,c,d,ax):   # sphere-average of P_J[V_ab] V_cd
    V=(lambda f,g:abr(f,g)) if ax else amul
    h=harm(V(a.Y,b.Y));W=V(c.Y,d.Y);sg=fmpq(-1) if ax else fmpq(1)
    return {J:sg*aavg(amul(g,W)) for J,g in h.items() if (a.l+b.l+J)%2==(1 if ax else 0)}
def ax_new(l1,l2,l3,l4,J):
    LJ=fmpq(LL(J));w=lambda a,b:D(T(a))*T(b)-T(a)*D(T(b))
    return integ(P*w(l1,l2)*w(l3,l4))*fmpq(-4)/(LJ*(LJ-2)) if J>=2 else fmpq(0)
memo={}
def mm(key,f):
    if key not in memo: memo[key]=f()
    return memo[key]
def t_channel(i,a,j,b,J):  # EB(i,a) -> EB(j,b)
    LJ=LL(J);return sum((sn(i,a,n)*sn(j,b,n)/(Nn(n)*(n*(n+1)-LJ)) for n in range(2,min(i+a,j+b)+1) if (n+J)%2==1),fmpq(0))
def EEBB(e1,e2,b3,b4):
    l=(e1.l,e2.l,b3.l,b4.l)
    if sum(l)%2: return fmpq(0)
    t=fmpq(0)
    for J,p in PiJ(e1,e2,b3,b4,0).items():
        if p!=0: t+=p*mm(('s',)+l+(J,),lambda:reg(lambda L:s_channel(*l,L,J),J,nrange(l[0],l[1],J)))
    for J,p in PiJ(e1,e2,b3,b4,1).items():
        if p!=0: t+=p*mm(('a',)+l+(J,),lambda:ax_new(*l,J))
    for x,y in((b3,b4),(b4,b3)):
        for J,p in PiJ(e1,x,e2,y,0).items():
            if p!=0: t+=p*mm(('t',e1.l,x.l,e2.l,y.l,J),lambda:t_channel(e1.l,x.l,e2.l,y.l,J))
    return t
# ---------- published EEEE formula -----------
def IJpol(l1,l2,l3,l4,L,J):
    L1,L2,L3,L4=[fmpq(LL(l)) for l in(l1,l2,l3,l4)];t1,t2,t3,t4=[T(l) for l in(l1,l2,l3,l4)];d1,d2,d3,d4=map(D,(t1,t2,t3,t4))
    S12,S34=SJ(l1,l2,L),SJ(l3,l4,L);H=H2(l1,l2,L);tot=fmpq(0)
    for n in nrange(l1,l2,J):
        tot+=integ(T(n)*S12)*integ(T(n)*S34)/(Nn(n)*(n*(n+1)-L))
    tt=t3*t4
    num=S12*(d3*t4*((L3-L4)/L-(L3-L4-2)/(L-2)-4/(L3-2))+t3*d4*((L3-L4+2)/(L-2)-(L3-L4)/L-2*(L3+L4-L)/(L4*(L4-2))))-exdiv(S12*X*tt,P)*(4*(L3+L4-L)/(L4*(L4-2))+8/(L3-2))
    P2=P*P;pt3,pt4,pt1,pt2=[exdiv(D(P*t),P) for t in(t3,t4,t1,t2)]
    num+=exdiv(H*tt*4,P2)*(2/(L-2))+H*d3*d4*(2/(L-2))-H*pt3*pt4*(((L-L3)**2-L4*(L+L3))/((L3-2)*(L4-2)*L4))-exdiv(H*tt,P)*((L3+3*L4-L)/L4)+H*tt*((L3+L4-L)/4)-P*H*d3*d4
    A=X*t1*t2*(16*L*(L1+L2-4)/((L1-2)*(L2-2)))+P2*(d1*t2*(L1-L2-L)+t1*d2*(L2-L1-L))+P*d1*t2*(8*L/(L1-2))+P*t1*d2*(8*L/(L2-2))
    B=exdiv(X*tt*16,P)-(8+P*L4)*d3*t4-(8+P*L3)*t3*d4+X*P*d3*d4*4
    num+=exdiv(A*B,P2)*(2/(L*(L-2)))
    num+=(t1*t2*(2*(L1+L2-L))+pt1*pt2*(16*L/((L1-2)*(L2-2))))*(exdiv(tt*4,P)+P*d3*d4)*(1/(L-2))
    return tot+integ(num)
def IJax(l1,l2,l3,l4,J):
    if J<2: return fmpq(0)
    L=fmpq(LL(J));L1,L2,L3,L4=[fmpq(LL(l)) for l in(l1,l2,l3,l4)];t1,t2,t3,t4=[T(l) for l in(l1,l2,l3,l4)]
    q=t4*(t1*t2*t3*(L2-L1)+(t1*D(t2)-D(t1)*t2)*2*(P*D(t3)+exdiv(D(P*t3),P)*(2*(L-2)/((L3-2)*L4))))
    return integ(q)*4/(L*(L-2))
def Ic(l1,l2,l3,l4):
    Ls=[fmpq(LL(l)) for l in(l1,l2,l3)];t=[T(l) for l in(l1,l2,l3)];t4=T(l4);d=[D(q) for q in t]
    q=exdiv(t4*X*X*t[0]*t[1]*t[2],P*P)*8*sum((a*(a-2) for a in Ls),fmpq(0))
    for k in range(3):
        i,j=[r for r in range(3) if r!=k];Li,Lj,Lk=Ls[i],Ls[j],Ls[k]
        q+=t4*t[k]*d[i]*d[j]*((Lk-2)*(sum(Ls,fmpq(0))+Lk-4))
        q+=exdiv(t4*X*d[k]*t[i]*t[j]*2,P)*(2*Li*(Li-3)+2*Lj*(Lj-3)+Lk*(Li+Lj-4)+8)
    return integ(q)*16/((Ls[0]-2)*(Ls[1]-2)*(Ls[2]-2))
def EEEE(a,b,c,d):
    if (a.l+b.l+c.l+d.l)%2: return fmpq(0)
    t=aavg(amul(amul(a.Y,b.Y),amul(c.Y,d.Y)))*mm(('c',a.l,b.l,c.l,d.l),lambda:Ic(a.l,b.l,c.l,d.l))
    for (i,j,k) in((a,b,c),(a,c,b),(b,c,a)):
        l=(i.l,j.l,k.l,d.l)
        for J,p in PiJ(i,j,k,d,0).items():
            if p!=0: t+=p*mm(('E',)+l+(J,),lambda:reg(lambda L:IJpol(*l,L,J),J,nrange(l[0],l[1],J)))
        for J,p in PiJ(i,j,k,d,1).items():
            if p!=0: t+=p*mm(('EA',)+l+(J,),lambda:IJax(*l,J))
    return t
if __name__=='__main__':
    import sys
    for q in sys.argv[1:]:
        L=[x for x in q.split(',')];g=[Lg(int(x[1]),int(x[2:])) for x in L]
        print(q,(EEEE if L[2][0]=='E' else EEBB)(*g)/2)
