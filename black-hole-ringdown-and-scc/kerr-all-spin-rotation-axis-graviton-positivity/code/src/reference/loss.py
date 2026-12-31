# certified loss on the axis: excited levels of sector A (m=2) and all levels of sector B (m=-2), for every a in a cell. python-flint balls, 256 bits.
import sys, bisect
from flint import arb, ctx
ctx.prec=256
PI=arb.pi();AMAX=arb(12)/37
def lo(x): return x.lower()
def hi(x): return x.upper()
def H(x,y): return x.union(y)
def h(t): # sup over the ball of |t|/(e^{2 pi |t|}-1)
    s=lo(abs(t))
    return 1/(2*PI) if not s>0 else hi(s/((2*PI*s).exp()-1))
def tsinh(t): # sup of |t|/(2 sinh pi|t|)
    s=lo(abs(t))
    return 1/(2*PI) if not s>0 else hi(s/(2*(PI*s).sinh()))
ME=[0,17,25,36,50,69,87,109,122,137,154,173,194,218,245];R={}
for fi,fn in enumerate(('rates.txt','ratesb.txt')):
    L=open(fn).read().split('\n');KE=[float(x) for x in L[0].split(':')[1].split()]
    for l in L[1:]:
        w=l.split()
        if len(w)>=4: R[int(w[0]),int(w[1])+7*fi,int(w[2])]=float(w[3])
assert len(R)==34*14*13
for k in R:
    if k[0]==0 and k[1]>=7: R[k]=0.   # kappa<=1/100 needs tail.cpp, which only covers 1/M<=.109
KE=[k*(1-1e-12) for k in KE]
def rmin(k0,k1,m0,m1,t0,t1): # smallest certified rate over all table cells met by the box (floats already padded outwards)
    i0=max(0,bisect.bisect_right(KE,k0)-1);i1=min(33,bisect.bisect_left(KE,k1)-1);best=99.
    if t0<-.075 or t1>.44: return 0.
    for i in range(i0,max(i0,i1)+1):
        for j in range(14):
            if ME[j+1]/1e3<m0 or ME[j]/1e3>m1: continue
            for q in range(13):
                if (-.035+.04*q)<t0 or (-.075+.04*q)>t1: continue
                best=min(best,R[i,j,q])
    return best
def lam(l2,om,c): # Lambda: l2 = lower bound of (l+1/2)^2, om = upper end, monotone (increasing in om,c ; decreasing in l)
    b2=l2-8-4*c-(15+AMAX**2)*om*om/2
    if not lo(b2)>arb(25)/4: return 1/(2*PI)
    b=lo(b2).sqrt();base=(arb(1).exp()*om/(4*b))
    if not hi(base)<1: return 1/(2*PI)
    v=(1-4/(b*b))**arb(-.5)*(2*b+3)*(2*b+1)/((2*b-3)*(2*b-1))*((6*PI+1)*om+2*b*base.log()).exp()/(2*PI)
    return hi(v) if v<1/(2*PI) else 1/(2*PI)
E1=28.;ME0=[9.25*1.16**k for k in range(0,60)]
def cell(a0,a1,u0,u1,sec,EB,om0=None):
    """upper bound of sup over the cell of u*sum ghat_l L_l ; ghat=S^2/(2c); requires omega>=OM0"""
    a=H(a0,a1);u=H(u0,u1);d=(1-a*a).sqrt();k0=2/(1+d);sg=2 if sec=='A' else -2
    t=(k0*u-sg*a)/d;ht=h(t);ts=tsinh(t);u1h=hi(u1);dh=1
    omlo=lo(u0/(a1*a1)) if om0 is None else arb(om0);omhi=(u1/(a0*a0)) if a0>0 else None
    su=u1h.sqrt()
    def mass(E): # u*ghat-mass through energy E: (1/2)(sqrt(u)/s+.4732 a/2) exp(sE sqrt(d)/2 + 4 sqrt(u) s [A])
        best=None;X=E/2+(4*float(su) if sec=='A' else 0)
        for k in (.75,.95,1.1,1.3):
            s=arb(k/X);v=(su/s+arb('.4732')*a1/2)/2*(s*arb(E)/2+(4*su*s if sec=='A' else 0)).exp()
            v=hi(v)
            if best is None or v<best: best=v
        return best
    L=[];Ms=[]
    tl,th=float(lo(t))-1e-9,float(hi(t))+1e-9
    for k in range(len(EB)-1): # bands [EB[k],EB[k+1]]
        E,E2=arb(EB[k]),arb(EB[k+1]);M=E**(arb(2)/3);M2=E2**(arb(2)/3);vals=[]
        # kappa^2 = eps sqrt(M)/4, eps=a/sqrt(ud)
        k2lo=float(lo(a0/(4*(u1*1).sqrt())*M.sqrt()))-1e-12;k2hi=float(hi((a1/(4*(u0*arb('.9459')).sqrt()) if om0 is None else 1/(4*(arb(om0)*arb('.9459')).sqrt()))*M2.sqrt()))+1e-12
        kl=max(0,k2lo)**.5*(1-1e-9);kh=k2hi**.5*(1+1e-9)
        con=arb(0)
        if kl<1:
            Mf,Mf2=float(M)*(1-1e-9),float(M2)*(1+1e-9);r=rmin(kl,min(kh,1.),1/Mf2,1/Mf,min(tl/Mf,tl/Mf2),max(th/Mf,th/Mf2)) if Mf>=1000/245. else 0
            Xlo=PI*(4*omlo+t)
            if r>0 and lo(Xlo)>arb('.3'):
                con=(-arb(r)*M).exp()*ts*(1+(-2*lo(4*PI*omlo+PI*t-arb(r)*M2)).exp() if lo(4*PI*omlo+PI*t-arb(r)*M2)>0 else 2)/(1-(-2*lo(Xlo)).exp())
                con=hi(con)
                if not con<ht: con=ht
            else: con=ht
        la=arb(0)
        if kh>1: # kappa>1: omega d <= (E/64)^{2/3}
            om_max=(E2/64)**(arb(2)/3)/arb('.9459')
            if omhi is not None and hi(omhi)<om_max: om_max=hi(omhi)
            if om_max>omlo:
                n=max(1,int(8*float((om_max/omlo).log()))+1);x=omlo;q=(om_max/omlo)**(arb(1)/n)
                for i in range(n):
                    y=x*q if i<n-1 else om_max;c=hi(a1*y);l2=E*(lo(x)*arb('.9459')).sqrt()+2-c*c-(0 if sec=='A' else 8*c)+arb('.25')
                    v=lam(lo(l2),hi(y),c)
                    if la<v: la=v
                    x=y
                if not la<ht: la=ht
        v=hi(con) if la<con else hi(la)
        L.append(v)
    # nonincreasing majorant and Abel summation
    for k in range(len(L)-2,-1,-1):
        if L[k]<L[k+1]: L[k]=L[k+1]
    tot=ht*mass(EB[0]) if False else arb(0);prev=arb(0);tot=arb(0)
    ms=[mass(E) for E in EB]
    # int L dmu <= L_first*mu(EB[0]) + sum_k L_k (m(E_{k+1})-m(E_k)) in Abel form with mu<=m : sum (L_{k}-L_{k+1}) m(E_{k+1})
    lev=[ht]+L
    for k in range(len(lev)-1): 
        x=lev[k]-lev[k+1]; x=hi(x) if x>0 else arb(0); tot+=x*ms[k]
    tot+=lev[-1]*ms[-1]
    # E above the last band: doublings with the uniform rate RTAIL for kappa<=1 and exp(-1.5 beta) for kappa>1
    tail=arb(0);E=EB[-1];big=None
    for j in range(40):
        M=arb(E)**(arb(2)/3);v=hi((-arb(RT)*M).exp()+ (-arb(3)/2*(arb(E)*(omlo*arb('.9459')).sqrt()/2).sqrt()).exp());big=v*mass(2*E);tail+=big;E*=2
    global LAST;LAST=(lev,ms,hi(tail+big))
    if '-v' in sys.argv: print([(round(EB[k],1),round(float(lev[k]),4),round(float((lev[k]-lev[k+1]).mid()*ms[k].mid()),3)) for k in range(min(len(lev)-1,32))],float(tail+big))
    return hi(tot+tail+big),float(lev[1]) if len(lev)>1 else 0
RT=min(v for (i,j,q),v in R.items() if j==0 and .04*q-.075<=.1 and .04*q-.035>=-.01)
assert RT>0
def lowQ(a0,a1,u1,sec):
    """sup over a in the cell, 0<u<=u1, omega<=1 of u*sum ghat L, by bands in Q"""
    om=arb(1) if not a0>0 or u1/(a0*a0)>1 else hi(u1/(a0*a0));c=hi(a1*om);t=H(arb(0),u1)*H(arb(1),arb('1.0282'))-(2 if sec=='A' else -2)*H(a0,a1)*H(arb(1),arb('1.0573'));ht=h(t);sh=8*c if sec=='A' else arb(0)
    def mass(Q):
        b=None
        for k in (.8,1.,1.3):
            tau=arb(k/max(Q-3.75+float(sh),1.));v=hi(a1/4*(1/tau+arb('.4732'))*(tau*(arb(Q)-arb('3.75')+sh)).exp())
            if b is None or v<b: b=v
        return b
    Qs=[6*1.12**k for k in range(60)];L=[]
    for Q in Qs[:-1]:
        v=lam(lo(arb(Q)-c*c-8*c+arb('.25')),om,c);L.append(v if v<ht else ht)
    for k in range(len(L)-2,-1,-1):
        if L[k]<L[k+1]: L[k]=L[k+1]
    lev=[ht]+L;tot=arb(0)
    for k in range(len(lev)-1):
        x=lev[k]-lev[k+1];tot+=(hi(x) if x>0 else arb(0))*mass(Qs[k])
    return hi(tot+lev[-1]*mass(Qs[-1])*2)     # beyond the last band Lambda falls superexponentially
EB=[8.3*1.09**k for k in range(15)];EB+=[EB[-1]*1.16**(1.5*k) for k in range(1,34)]
def total(a0,a1,umax=30.):
    pre=hi((1+a1*a1)**(arb(3)/2)/(2*PI*PI*(1-a1*a1).sqrt()));out={}
    for sec in 'AB':
        s=arb(0);us=.02
        v=lowQ(a0,a1,arb(us),sec)
        if not a0>0 or us/float(a0)**2>1:
            w,_=cell(a0,a1,arb(0),arb(us),sec,EB,1.)
            if v<w: v=w
        s+=v*us;low=v*us;x=us;row=[]
        while x<umax:
            y=x*(1.12 if x<2 else 1.3);v,_=cell(a0,a1,arb(x),arb(y),sec,EB);s+=v*(arb(y)-arb(x));row.append(float(v));x=y
        out[sec]=(hi(s*pre),hi(low*pre))
    return out
import glob
XT=sorted([float(x) for x in l.split()] for f in glob.glob('exc[AB]?.txt') for l in open(f))
XS=[r[0] for r in XT]
def xrows(c0,c1):
    i=bisect.bisect_right(XS,c0)-1;rows=[]
    if i<0: return None
    x=c0
    while x<c1:
        if i>=len(XT) or XT[i][0]>x*(1+1e-12): return None
        rows.append(XT[i]);x=XT[i][1];i+=1
    return rows
def cellA(a0,a1,u0,u1,skip0,d0=None):
    """u*sum ghat L for sector A using certified levels where the table covers c ; skip0: ground state accounted as gain"""
    v,_=cell(a0,a1,u0,u1,'A',EB);lev,ms,tl=LAST;best=v
    if not a0>0: return best
    rows=xrows(float(u0/a1)*(1-2e-6),float(u1/a0)*(1+2e-6))
    if not rows: return best
    J=(len(rows[0])-3)//2;ql=[min(r[2+2*j] for r in rows)-1e-4 for j in range(J+1)];gh=[max(r[3+2*j] for r in rows)*(1+1e-6)+1e-6 for j in range(J)]   # padding above the 7-digit print rounding
    def EL(j):
        n=a0*(arb(ql[j])-2)-6*u1
        return lo(n/u1.sqrt()) if n>0 else arb(0)
    def kof(E): # index k with lev[k] valid for energies >= E
        k=0
        while k<len(EB) and not E<arb(EB[k]): k+=1
        return min(k,len(lev)-1)
    acc=arb(0)
    for j in range(J+1):
        k=kof(EL(j));T=arb(0)
        for i in range(k,len(lev)-1):
            x=lev[i]-lev[i+1];T+=(hi(x) if x>0 else arb(0))*ms[i]
        T=hi(acc+T+lev[-1]*ms[-1]+tl)
        if T<best: best=T
        if j<J and not (j==0 and skip0): acc+=lev[k]*arb(gh[j])*u1
    return best
RT2=min(v for (i,j,q),v in R.items() if j==0 and q>=1);assert RT2>0
def far_u(a0,a1,sec,U):
    """integral over u>=U of u*sum ghat L : thermal below E*=(t/.44)^{3/2}, contour rate RT2 (all tau in [-.035,.44]) above, exp(-1.5 beta) for kappa>1"""
    tot=arb(0);x=arb(U);last=None
    for k in range(60):
        y=2*x;t0=x-arb('.7') if sec=='A' else x;Es=(y*arb('1.13')+arb('.7'))/arb('.43');Es=hi(Es**arb('1.5'));Es=Es if Es>5000 else arb(5000)
        def mass(E):
            X=E/2+4*y.sqrt();s=1/X;return hi((y.sqrt()/s+arb('.4732')*a1/2)/2*arb('1.0001').exp())
        ts=t0/(2*(PI*t0).sinh());v=2*ts*mass(Es);E=Es
        for j in range(40): v+=(3*ts*(-arb(RT2)*E**(arb(2)/3)).exp()+(-arb(3)/2*(E*(x*arb(9)).sqrt()/2).sqrt()).exp())*mass(2*E)*2;E=2*E
        last=hi(v*(y-x));tot+=last;x=y
        if last<arb(10)**-200: break
    return hi(tot+last)
