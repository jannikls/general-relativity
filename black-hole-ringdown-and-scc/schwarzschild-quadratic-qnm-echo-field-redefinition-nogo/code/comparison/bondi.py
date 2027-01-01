# strain map at scri: C2 = Psi2^RW + Delta1 - offset ; exact rational arithmetic for sample sigma1,sigma2 ; M=1
import sympy as sp, pickle, itertools, sys, time
from fractions import Fraction as F
from sympy.polys.rings import ring
from sympy import QQ
t0=time.time()
# Laurent series in 1/r truncated: dict k->coef (coef of r^k), keep k>=KMIN
KMIN=-7
class Ser(dict):
    def __add__(a,b):
        if not isinstance(b,Ser): b=Ser({0:F(b)}) if b else Ser()
        o=Ser(a)
        for k,v in b.items(): o[k]=o.get(k,F(0))+v
        return o
    __radd__=__add__
    def __neg__(a): return Ser({k:-v for k,v in a.items()})
    def __sub__(a,b): return a+(-b if isinstance(b,Ser) else -b)
    def __rsub__(a,b): return (-a)+b
    def __mul__(a,b):
        if not isinstance(b,Ser): return Ser({k:v*b for k,v in a.items()})
        o=Ser()
        for i,x in a.items():
            if x:
                for j,y in b.items():
                    if i+j>=KMIN and y: o[i+j]=o.get(i+j,F(0))+x*y
        return o
    __rmul__=__mul__
    def d(a): return Ser({k-1:v*k for k,v in a.items() if k})
    def integ(a):
        assert a.get(-1,0)==0,('log',a.get(-1)); return Ser({k+1:v/(k+1) for k,v in a.items() if v})
r=Ser({1:F(1)}); ri=Ser({-1:F(1)}); one=Ser({0:F(1)}); f=one-ri*F(2)
def inv(a):
    k0=max(k for k,v in a.items() if v); c=a[k0]; x=Ser({k-k0:v/c for k,v in a.items() if k!=k0}); o=one; p=one
    for _ in range(14): p=p*(-x); o=o+p
    return Ser({k-k0:v/c for k,v in o.items()})
fi=inv(f)
def zer(l):
    la=F((l-1)*(l+2),2); n=(r*r*r*(la*la*(la+1))+r*r*(3*la*la)+r*(9*la)+one*9)*2; d=r*r*r*(r*la+one*3)*(r*la+one*3); return n*inv(d)  # V/f
def mode(s):
    # psi=e^{s u} sum a_n r^-n : f psi''+f' psi' -2 s psi' -(V/f) psi=0
    Vf=zer(2); a=Ser({0:F(1)}); fp=f.d()
    for n in range(1,9):
        res=f*a.d().d()+fp*a.d()-a.d()*(2*s)-Vf*a
        # coefficient r^{-n-1}: unknown a_n contributes 2 s n
        a[-n]=-res.get(-n-1,F(0))/(2*s*n)
    psi=a; Dr=lambda q: q.d()-q*fi*s ; Dt=lambda q:q*s
    la=F(2)
    A=(r*r*(la*(la+1))+r*(3*la)+one*6)*inv(r*r*(r*la+one*3)); B=(r*r*la-r*(3*la)-one*3)*inv(r*(r-one*2)*(r*la+one*3))
    K=f*Dr(psi)+A*psi; H=(psi*ri*F(3)-K)*((one*4+ri*6)*fi*F(1,2))+r*Dr(K); L=r*(Dr(Dt(psi))+B*Dt(psi))
    huu=f*H; hur=H+L; hrr=(H+L)*fi*2
    X=(hrr*F(1,2)).integ()
    def finish(X0):
        XX=X+one*X0; b=(XX*ri*ri).integ(); Z=r*(b*6-K)*F(1,2); hurB=hur-f*XX.d()-Z.d()-XX*s; return XX,b,Z,hurB
    e0=finish(F(0))[3].get(0,F(0)); e1=finish(F(1))[3].get(0,F(0)); X0=-e0/(e1-e0)
    XX,b,Z,hurB=finish(X0)
    chk={k:v for k,v in hurB.items() if v and k>=-3}; assert not chk,chk
    return dict(s=s,psi=psi,huu=huu,hur=hur,hrr=hrr,K=K,X=XX,Z=Z,b=b,G=b*2)
# 4D tensors: angular dependence exact: polynomials in (S=sin,C=cos) evaluated: represent as function on theta via sympy ring in S,C with 1/S
# use fields as sum over angular monomials S^i C^j (i may be negative) times Ser
class T(dict):
    def __add__(a,b):
        o=T(a)
        for k,v in b.items(): o[k]=o[k]+v if k in o else v
        return o
    def __mul__(a,b):
        if isinstance(b,(int,F)): return T({k:v*F(b) for k,v in a.items()})
        if isinstance(b,Ser): return T({k:v*b for k,v in a.items()})
        o=T()
        for (i,j),x in a.items():
            for (k,l),y in b.items():
                z=x*y; key=(i+k,j+l); o[key]=o[key]+z if key in o else z
        return o.red()
    def red(a): # C^2=1-S^2
        o=T(); st=list(a.items())
        while st:
            (i,j),v=st.pop()
            if j>=2: st+= [((i,j-2),v),((i+2,j-2),-v)]
            else: o[(i,j)]=o[(i,j)]+v if (i,j) in o else v
        return o
    def dth(a):
        o=T()
        for (i,j),v in a.items():
            if i: o=o+T({(i-1,j+1):v*F(i)})
            if j: o=o+T({(i+1,j-1):v*F(-j)})
        return o.red()
    def dr(a): return T({k:v.d() for k,v in a.items()})
# imaginary unit: phi-derivative gives i*m ; keep phi-components with explicit factor: use rescaled coordinate: write phi-index with factor i absorbed: d_phi -> i m. define tilde: component_phi = i * c_phi, so all real.
# coordinate phi = i*q?  take q=-i phi => e^{2 i phi}=e^{-2 q}... real metric: r^2 S^2 dphi^2 = -r^2 S^2 dq^2, phi= i q -> e^{2 i phi}=e^{-2q}.
Z_=T()
def sc(x,ang=((0,0),)): return T({a:x for a in ang})
g0=[[T() for _ in range(4)] for _ in range(4)]
g0[0][0]=sc(-f); g0[0][1]=g0[1][0]=sc(-one); g0[2][2]=sc(r*r); g0[3][3]=T({(2,0):-(r*r)})
def dd(t,i,s,m):
    return t*F(1)*Ser({0:s}) if i==0 else t.dr() if i==1 else t.dth() if i==2 else t*F(-m)   # d_q e^{-m q}
def lie(xi,sx,mx,h,sh,mh):
    out=[[T() for _ in range(4)] for _ in range(4)]
    dx=[[dd(xi[c],a,sx,mx) for a in range(4)] for c in range(4)]
    for a in range(4):
        for b in range(a,4):
            t=T()
            for c in range(4):
                if h[a][b] and xi[c]: 
                    q=dd(h[a][b],c,sh,mh)
                    if q: t=t+xi[c]*q
                if h[c][b] and dx[c][a]: t=t+h[c][b]*dx[c][a]
                if h[a][c] and dx[c][b]: t=t+h[a][c]*dx[c][b]
            out[a][b]=out[b][a]=t.red()
    return out
def build(md):
    Y=(2,0)
    h=[[T() for _ in range(4)] for _ in range(4)]
    h[0][0]=T({Y:md['huu']}); h[0][1]=h[1][0]=T({Y:md['hur']}); h[1][1]=T({Y:md['hrr']}); h[2][2]=T({Y:r*r*md['K']}); h[3][3]=T({(4,0):-(r*r*md['K'])})
    # xi^th = b dY/dth ; xi^q = b g^{qq}_{unit} d_q Y = b*(-1/S^2)*(-2) S^2 
    xi=[T({Y:md['X']}),T({Y:md['Z']}),T({(1,1):md['b']*2}),T({(0,0):md['b']*2})]
    return h,xi
def evalT(t,S2,C): # evaluate at sin^2, cos given rational S (use S=3/5,C=4/5)
    S=F(3,5);C=F(4,5); o=Ser()
    for (i,j),v in t.items(): o=o+v*(S**i*C**j)
    return o
def functional(h,s,l=4,p=4):
    # Y=S^p e^{-p q}; S=3/5,C=4/5
    S=F(3,5);C=F(4,5); Y=S**p; Yt=p*S**(p-1)*C; Ytt=p*(p-1)*S**(p-2)*C*C-p*S**p; m=p
    E=lambda a,b: evalT(h[a][b],0,0)
    huu=E(0,0)*(1/Y);hur=E(0,1)*(1/Y);hrr=E(1,1)*(1/Y); ju=E(0,2)*(1/Yt); jr=E(1,2)*(1/Yt)
    cj={k:v for k,v in (E(0,3)*(1/(-m*Y))-ju).items() if v}; assert not cj,('ju',cj)
    Lh=F(l*(l+1),2)
    # p_AB = r^2(K Om Y + G Y_AB); Y_tt=Ytt+Lh Y ; phi-phi: Y_pp = -m^2 Y + S C Yt + Lh S^2 Y -> q: minus sign
    a1,b1=Y,Ytt+Lh*Y; a2,b2=-(S*S*Y),-(-m*m*Y+S*C*Yt+Lh*S*S*Y)
    e1=E(2,2)*ri*ri; e2=E(3,3)*ri*ri; det=a1*b2-a2*b1
    K=(e1*b2-e2*b1)*(1/det); G=(e2*a1-e1*a2)*(1/det)
    # off diag check: Y_{th q}: i.e. d_th d_q Y - cot d_q Y = -m(Yt - C/S Y)
    ck={k:v for k,v in (E(2,3)*ri*ri-G*(-m*(Yt-C/S*Y))).items() if v}; assert not ck,('G',ck)
    du=lambda x:x*s
    eu=ju-r*r*du(G)*F(1,2); er=jr-r*r*G.d()*F(1,2)
    # inverse metric u,r: g^uu=0,g^ur=-1,g^rr=f ; r^a: r^u=-1,r^r=f
    fp=f.d()
    # Christoffels of -f du^2-2dudr : G^u_uu=-f'/2 , G^r_uu= f f'/2, G^r_ur= f'/2
    tuu=huu-(du(eu)-( eu*(-(fp*F(1,2))) + er*(f*fp*F(1,2)) ))*2
    tur=hur-(du(er)+eu.d()-(er*(fp*F(1,2)))*2)
    trr=hrr-er.d()*2
    ru=lambda A_u,A_r: f*A_r-A_u
    Kt=K+G*Lh-ri*2*ru(eu,er)
    rrh=tuu-f*tur*2+f*f*trr
    Lam=one*F((l-1)*(l+2))+ri*6
    return r*(Kt+inv(Lam)*2*(rrh-r*(f*Kt.d()-du(Kt))))*F(2,l*(l+1)), dict(K=K,G=G)
def Delta(s1,s2):
    m1,m2=mode(s1),mode(s2); h1,x1=build(m1); h2,x2=build(m2)
    # linear test: functional of (h1+Lie g0) = psi
    L1=lie(x1,s1,2,g0,F(0),0); L2=lie(x2,s2,2,g0,F(0),0)
    hb=[[h1[a][b]+L1[a][b] for b in range(4)] for a in range(4)]
    P,_=functional(hb,s1,2,2); d={k:v for k,v in (P-m1['psi']).items() if v and k>=-3}; assert not d,('lin',d)
    P,_=functional(h1,s1,2,2); d={k:v for k,v in (P-m1['psi']).items() if v and k>=-3}; assert not d,('lin0',d)
    parts=[lie(x1,s1,2,h2,s2,2),lie(x2,s2,2,h1,s1,2),lie(x1,s1,2,L2,s2,2),lie(x2,s2,2,L1,s1,2)]
    w=[F(1,2),F(1,2),F(1,4),F(1,4)]
    h=[[sum((parts[i][a][b]*w[i] for i in range(4)),T()).red() for b in range(4)] for a in range(4)]
    P,_=functional(h,s1+s2)
    return P,m1,m2
# Q bilinear on outgoing modes
Sx,Qr=pickle.load(open('Schi.pkl','rb'))
rs=sp.Symbol('r')
def ser_of(expr):
    n,d=sp.fraction(sp.together(sp.sympify(expr))); f_=lambda q: Ser({m[0]:F(int(c.p),int(c.q)) for m,c in sp.Poly(q,rs).terms()})
    return f_(n)*inv(f_(d))
Qs={m:ser_of(e) for m,e in Qr.items()}
def jets(md):
    s=md['s']; psi=md['psi']; o={0:psi}
    dv=lambda x: f*x.d()*F(1,2); du=lambda x: x*s-dv(x)   # in (u,r) coords: d_t=s ; d_r*|t = f d_r - s ; dv=(dt+d*)/2 = f d_r/2 ; du= s - f d_r/2
    x=psi
    for k in range(1,8): x=du(x); o[k]=x
    x=psi
    for k in range(1,8): x=dv(x); o[7+k]=x
    return o
def bil(Qs,j1,j2):
    o=Ser()
    for m,c in Qs.items():
        ix=[i for i,k in enumerate(m) for _ in range(k)]; o=o+c*(j1[ix[0]]*j2[ix[1]]+j1[ix[1]]*j2[ix[0]])*F(1,2)
    return o
rows=[]
smp=[(F(1),F(1)),(F(1),F(2)),(F(1),F(3)),(F(2),F(3)),(F(1,2),F(3)),(F(2),F(2)),(F(3),F(5)),(F(1),F(5)),(F(1,3),F(2)),(F(4),F(3)),(F(7,2),F(1,2)),(F(5),F(1,3))]
from flint import fmpq_mat,fmpq
for s1,s2 in smp:
    P,m1,m2=Delta(s1,s2); q=bil(Qs,jets(m1),jets(m2)); tot=P+q
    big={k:v for k,v in tot.items() if v and k>0}
    off=F(1,90)*(-F(1,2)*s1*s2/(s1+s2)+(s1+s2)/2)
    rows.append((s1,s2,tot.get(0,F(0))-off,big))
    if len(rows)<3: print(s1,s2,'Delta1',{k:str(v) for k,v in P.items() if k>=0},'Q',{k:str(v) for k,v in q.items() if k>=0},'growing left',big)
# fit : 1, (s1+s2), s1s2, (s1+s2)^2, s1 s2 (s1+s2), (s1+s2)^3, s1^2 s2^2, s1s2/(s1+s2)
bas=lambda a,b:[1,a+b,a*b,(a+b)**2,a*b*(a+b),(a+b)**3,a*a*b*b,a*b/(a+b)]
Am=fmpq_mat([[fmpq(F(x).numerator,F(x).denominator) for x in bas(a,b)+[v]] for a,b,v,_ in rows])
E_,rk=Am.rref(); print('rank',rk); print([str(E_[i,8]) for i in range(rk)],'consistent',all(E_[i,8]==0 for i in range(rk) if all(E_[i,j]==0 for j in range(8))))
print('growing terms cancel:',all(not b for *_,b in rows),time.time()-t0)
