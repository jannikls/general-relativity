# exact linear response of a smooth BPS two-centre solution (5D minimal sugra, G2 sigma model) to a purely gravitational l=2,m=0 tide. d=1.
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as sp, sys
from flint import fmpq, fmpq_mat
import g2, poiss
from g2 import br, co, el, tr, hp, kk, pp, tau
Q=lambda x: fmpq(int(sp.Rational(x).p),int(sp.Rational(x).q))
Fq=fmpq
zero=fmpq_mat(7,7)
# --- the two sl2 ideals of k ; pick the one acting on p with ad(h)^2 = const
k0,k1,k2,k3,k4,k5=kk
I1=[6*k1+k3,2*k2+k4,-2*k0+k5]; I2=[3*(-2*k1+k3),-6*k2+k4,6*k0+k5]
def adsq(h):  # eigenvalue test on p
    x=[co(br(h,br(h,q))) for q in pp]; y=[co(q) for q in pp]; return x,y
def is_doublet(I):
    x,y=adsq(I[0]); lam=None
    for a,b in zip(x,y):
        k=[i for i in range(14) if b[i]!=0][0]; l=a[k]/b[k]
        if lam is None: lam=l
        if any(a[i]!=lam*b[i] for i in range(14)): return None
    return lam
l1,l2=is_doublet(I1),is_doublet(I2)
Ih,Ib=(I1,I2) if l1 is not None else (I2,I1); lam=l1 if l1 is not None else l2
sq=sp.sqrt(sp.Rational(int(lam.p),int(lam.q))); assert sq.is_rational
hB=Ih[0]*(1/Q(sq))                                # BPS grading element, eigenvalues +-1 on p, +-2,0 on k
half=Fq(1,2)
up=lambda x: (x+br(hB,x))*half; dn=lambda x: (x-br(hB,x))*half      # projectors p -> p_{+1}, p_{-1}
Zp=Ih[1]+Ih[2]; 
if co(br(hB,Zp))!=co(2*Zp): Zp=Ih[1]-Ih[2]
assert co(br(hB,Zp))==co(2*Zp)
Fm=Ih[1]+Ih[2] if co(br(hB,Ih[1]+Ih[2]))==co(-2*(Ih[1]+Ih[2])) else Ih[1]-Ih[2]; assert co(br(hB,Fm))==co(-2*Fm)
eb=Ib[1]+Ib[2]; fb=Ib[1]-Ib[2]; hbb=br(eb,fb)       # sl2_b
# highest weight vector in p_+
v=None
for q in pp:
    w=br(eb,br(eb,br(eb,up(q))))
    if w!=zero: v=w; break
assert br(eb,v)==zero and (v*v)==zero                 # long-root nilpotent: v^2=0 in the 7
def rank1(t):
    x=v; out=v; f=Fq(1)
    for n in (1,2,3): x=br(fb,x); f=f*t/n; out=out+f*x
    return out
yU=hp; ym,yp=dn(hp),up(hp); hh=tr(hp,hp)
comp=lambda X: tr(X,hp)/hh
F4=13
B0=[g2.Ha,g2.Hb]; g0=[hB]+Ib                          # degree-0 part of k
Pp=[]                                                 # basis of p_{+1}
for q in pp:
    c=up(q)
    if fmpq_mat(len(Pp)+1,14,[x for y in Pp+[c] for x in co(y)]).rank()==len(Pp)+1: Pp.append(c)
assert len(Pp)==4
Gs={k:poiss.solve(S,par=(sum(next(iter(S)))%2)) if S else {} for k,S in poiss.src.items()}
# ---- Laurent expansions of rLeft^a r2^b: at centres (about r_i=0) and at infinity (origin z0)
def leg(poly_c):   # dict power->coef in c  -> Legendre coefficients
    P=sp.Poly(sum(v*sp.Symbol('c')**k for k,v in poly_c.items()),sp.Symbol('c')) if poly_c else sp.Poly(0,sp.Symbol('c')); c=sp.Symbol('c'); out={}
    while not P.is_zero:
        n=P.degree(); L=sp.Poly(sp.legendre(n,c),c); a=P.LC()/L.LC(); out[n]=a; P=P-a*L
    return out
def powser(al,be,p,n):   # (1+al*x+be*x^2)^(p/2) up to x^n ; al,be polys in c as dict ; returns list of dicts
    c=sp.Symbol('c'); x=sp.Symbol('x'); q=al*x+be*x**2; o=[sp.Integer(0)]*(n+1); bc=sp.Integer(1); qq=sp.Integer(1)
    for k in range(n+1):
        e=sp.Poly(sp.expand(bc*qq),x)
        for (i,),cf in e.terms():
            if i<=n: o[i]+=cf
        bc=bc*(sp.Rational(p,2)-k)/(k+1); qq=sp.expand(qq*q)
    return [sp.expand(e) for e in o]
def local(G,cen,nmax=0):   # coefficient dict {(power,l):val} up to r^nmax
    c=sp.Symbol('c'); o={}
    for (a,b),val in G.items():
        p0,oth=(a,b) if cen==1 else (b,a)
        s=powser((2*c if cen==1 else -2*c),sp.Integer(1),oth,max(0,nmax-p0))
        for i,e in enumerate(s):
            if p0+i<=nmax:
                for (k,),cf in sp.Poly(e,c).terms() if e!=0 else []: o.setdefault(p0+i,{}); o[p0+i][k]=o[p0+i].get(k,0)+cf*val
    return {(n,l):x for n,P in o.items() for l,x in leg(P).items() if x!=0}
def infty(G,z0,nmin=-3):
    c=sp.Symbol('c'); o={}; e1=sp.Rational(1,2)-z0; e2=-sp.Rational(1,2)-z0
    for (a,b),val in G.items():
        n=a+b-nmin
        if n<0: continue
        s1=powser(-2*e1*c,e1**2,a,n); s2=powser(-2*e2*c,e2**2,b,n)
        for i in range(n+1):
            e=sp.expand(sum(s1[j]*s2[i-j] for j in range(i+1)))
            if e!=0:
                for (k,),cf in sp.Poly(e,c).terms(): o.setdefault(a+b-i,{}); o[a+b-i][k]=o[a+b-i].get(k,0)+cf*val
    return {(n,l):x for n,P in o.items() for l,x in leg(P).items() if x!=0}
dip1=lambda: {(-3,2):sp.Rational(1,2),(-1,0):-sp.Rational(1,2),(-3,0):-sp.Rational(1,2)}  # z'/rLeft^3 = (r2^2-rLeft^2-1)/(2 rLeft^3)
dip2=lambda: {(2,-3):-sp.Rational(1,2),(0,-1):sp.Rational(1,2),(0,-3):sp.Rational(1,2)}    # (z+1/2)/r2^3 = (r2^2-rLeft^2+1)/(2r2^3)
LOC={}
def Lc(name,G,cen):
    if (name,cen) not in LOC: LOC[name,cen]=local(G,cen)
    return LOC[name,cen]
def solve(t1,t2,verbose=False):
    g1,g2_=rank1(Q(t1)),rank1(Q(t2)); nu=lambda X: co(X)[F4]
    kap=nu(br(g1,g2_)); n1,n2=nu(g1),nu(g2_)
    if kap==0 or n1==0 or n2==0: return None
    c2=-2*n1/kap; c1=2*n2/kap; G1,G2=c1*g1,c2*g2_
    m1,m2=comp(G1)/2,comp(G2)/2; M=m1+m2
    if M==0: return None
    assert nu(G1)+nu(br(G1,G2))/2==0 and nu(G1+G2)==0
    # force balance -> z0 and phi2-phi1
    B1,B2=tr(G1,ym),tr(G2,ym); BZ=tr(br(G1,G2),Fm)
    s=lambda x: sp.Rational(int(x.p),int(x.q))
    z0=s((B1-B2)/(B1+B2))/2; assert z0==s((m1-m2)/M)/2
    dA=lambda z: 2*(z-z0)
    # F1 = B1*A'(z1)*1 + d/dz(1/r2)|_1 * [tr(G1,c2)+tr(c1,G2)] = 0 ;  c_i=phi_i [G_i,F]
    #  tr(G1,[G2,F])=tr([G1,G2],F)=BZ ; tr([G1,F],G2)=-BZ ; d/dz(1/r2) at z=1/2 is -1
    dphi=s(B1)*dA(sp.Rational(1,2))/s(BZ)          # phi2-phi1
    # unknowns: phi1, b1..b2(8), D1,D2(8), k0,k1(8), dz1,dz2, xi0^(1),xi0^(2) (8)
    names=['phi1']+['b%d%d'%(i,j) for i in (1,2) for j in range(4)]+['D%d%d'%(i,j) for i in (1,2) for j in range(4)]+['k%d%d'%(i,j) for i in (0,1) for j in range(4)]+['dz1','dz2']+['x%d%d'%(i,j) for i in (1,2) for j in range(4)]
    nU=len(names)+1; ix={n:i for i,n in enumerate(names)}; one=nU-1
    # linear-in-unknown Lie algebra valued objects: dict idx->matrix
    def L(*t):
        o={}
        for coef,ob in t:
            for i,X in ob.items(): o[i]=o.get(i,zero)+Q(coef)*X if not isinstance(coef,fmpq) else o.get(i,zero)+coef*X
        return o
    ad=lambda A,ob: {i:br(A,X) for i,X in ob.items()}
    c1o={ix['phi1']:br(G1,Fm)}; c2o={ix['phi1']:br(G2,Fm),one:Q(dphi)*br(G2,Fm)}
    # harmonic pieces of X_-:  y_-(A2-2 z0 z + z0^2) + c1 u + c2 v
    Xm={'A':{one:ym},'z':{one:Q(-2*z0)*ym},'1':{one:Q(z0**2-0)*ym},'u':c1o,'v':c2o}
    # note A2 = z^2-rho^2/2 about the midpoint; (z-z0)^2-rho^2/2 = A2-2 z0 z+z0^2
    fn={'A':poiss.A2,'z':poiss.z,'1':poiss.one,'u':poiss.u,'v':poiss.v}
    terms=[]   # (name, scalar function, coefficient object) for X_+
    G12=br(G1,G2); q=Fq(1,4)
    for nm,ob in Xm.items():
        for key,cf in (('uu',ad(G1,ad(G1,ob))),('vv',ad(G2,ad(G2,ob))),('uv',L((1,ad(G1,ad(G2,ob))),(1,ad(G2,ad(G1,ob))))),('w',ad(G12,ob))):
            if Gs[nm,key]: terms.append((nm+key,Gs[nm,key],L((q,cf))))
    for nm,ob in (('A',{one:yp}),('z',{one:Q(-2*z0)*yp}),('1',{one:Q(z0**2)*yp})): terms.append((nm,fn[nm],ob))
    vec=lambda pre: {ix[pre+str(j)]:Pp[j] for j in range(4)}
    terms+=[('u',poiss.u,vec('b1')),('v',poiss.v,vec('b2')),('d1',dip1(),vec('D1')),('d2',dip2(),vec('D2')),('1',fn['1'],vec('k0')),('z',poiss.z,vec('k1'))]
    eqs=[]
    def eq(ob,idx=range(14)):
        M_=[co(ob.get(i,zero)) for i in range(nU)]
        for a in idx: eqs.append([M_[i][a] for i in range(nU)])
    def coef_inf(key):
        o={}
        for nm,G,ob in terms:
            if (nm,'i',z0) not in LOC: LOC[nm,'i',z0]=infty(G,z0)
            x=LOC[nm,'i',z0].get(key,0)
            if x!=0: o=L((1,o),(x,ob))
        return o
    def coef_loc(cen,key,T=terms):
        o={}
        for nm,G,ob in T:
            x=Lc(nm,G,cen).get(key,0)
            if x!=0: o=L((1,o),(x,ob))
        return o
    Tm=[(nm,fn[nm],ob) for nm,ob in Xm.items()]
    # infinity: X_+ = y_+ r^2 Legendre quadrupole + (no r P_l beyond, no constant)
    chk=coef_inf((2,2)); assert all((X==zero if i!=one else X==yp) for i,X in chk.items())
    for key in ((1,1),(0,0)): eq(coef_inf(key))
    dQ={}
    for cen,Gi,Gj,sgn in ((1,G1,G2,-1),(2,G2,G1,1)):
        phi={ix['phi1']:Fm} if cen==1 else {ix['phi1']:Fm,one:Q(dphi)*Fm}
        n=Gj; gr=Fq(sgn)*Gj       # n_i=Gj/d ; d/dz (1/r_j) at centre i
        Xm0=coef_loc(cen,(0,0),Tm); xim=L((Fq(1,2),Xm0),(Fq(-1,2),ad(n,phi)))
        xi0={ix['x%d%d'%(cen,j)]:g0[j] for j in range(4)}
        dz={ix['dz%d'%cen]:Gi}
        a3=lambda A,B,C,ob: ad(A,ad(B,ad(C,ob)))
        # pole orders
        eq(coef_loc(cen,(-3,0)))
        eq(L((1,coef_loc(cen,(-2,0))),(Fq(-1,4),ad(Gi,ad(Gi,xim))),(Fq(-1,24),L((1,a3(Gi,Gi,n,phi)),(1,a3(Gi,n,Gi,phi)),(1,a3(n,Gi,Gi,phi))))))
        eq(L((1,coef_loc(cen,(-2,1))),(-1,dz)))
        eq(L((1,coef_loc(cen,(-1,0))),(-1,ad(Gi,xi0)),(Fq(-1,4),L((1,ad(Gi,ad(n,xim))),(1,ad(n,ad(Gi,xim))))),(Fq(-1,24),L((1,a3(Gi,n,n,phi)),(1,a3(n,Gi,n,phi)),(1,a3(n,n,Gi,phi))))))
        # xi_1 from the constant
        c0=L((1,coef_loc(cen,(0,0))),(-1,ad(n,xi0)),(Fq(-1,4),ad(n,ad(n,xim))),(Fq(-1,24),a3(n,n,n,phi)),(1,{ix['dz%d'%cen]:gr}))
        xip=L((Fq(1,2),c0)); xi=L((1,phi),(1,xim),(1,xi0),(1,xip))
        Qi=Gi+Fq(1,2)*br(Gi,Gj); dQ[cen]=ad(Qi,xi); eq(dQ[cen],range(9,14))
    row=[Fq(0)]*nU; row[ix['dz1']]=m1; row[ix['dz2']]=m2; eqs.append(row)      # centre of mass fixed
    A=fmpq_mat(len(eqs),nU,[x for r in eqs for x in r]); R,rk=A.rref()
    piv=[]; 
    for i in range(rk): piv.append(next(j for j in range(nU) if R[i,j]!=0))
    if one in piv: return dict(ok=False,rk=rk,m1=s(m1),m2=s(m2))
    free=[j for j in range(nU-1) if j not in piv]
    sol={}
    for i,j in enumerate(piv):
        dep=[k for k in free if R[i,k]!=0]; sol[names[j]]=(-R[i,one],dep)
    uniq=all(not sol.get(k,(0,[1]))[1] for k in ['phi1','dz1','dz2']+['b%d%d'%(a,b) for a in (1,2) for b in range(4)])
    val=lambda k: sol[k][0] if k in sol else Fq(0)
    X=[val(names[i]) if i<nU-1 else Fq(1) for i in range(nU)]
    ev=lambda ob: sum((X[i]*Y for i,Y in ob.items()),zero)
    # response: coefficient of r^-3 PolyRight in the h' component of X_- + X_+
    Tall=terms+Tm; K=sp.Integer(0); o={}
    for nm,G,ob in Tall:
        key=(nm,'i',z0)
        if key not in LOC: LOC[key]=infty(G,z0)
        x=LOC[key].get((-3,2),0)
        if x!=0: K+=x*s(comp(ev(ob)))
    ddz=s(val('dz1')-val('dz2')); mu=s(m1*m2/M)
    Kd=2*2*mu*ddz                                # from the displacement alone:  comp(Gi)=+2 m_i  (N = 2m/r h, tide X=+h r^2 PolyRight means E=-1)
    k2=K/(2*s(M)**5); return dict(ok=True,uniq=uniq,rk=rk,nU=nU,free=[names[j] for j in free],m1=s(m1),m2=s(m2),M=s(M),z0=z0,dd=ddz,K=K,Kd=Kd,k2=k2,k2d=Kd/(2*s(M)**5),phi=(s(val('phi1')),s(val('phi1'))+dphi),nut=(s(nu(G1)),s(co(G12)[F4])),G=(G1,G2))

def system(t1,t2,verbose=False):
    g1,g2_=rank1(Q(t1)),rank1(Q(t2)); nu=lambda X: co(X)[F4]
    kap=nu(br(g1,g2_)); n1,n2=nu(g1),nu(g2_)
    if kap==0 or n1==0 or n2==0: return None
    c2=-2*n1/kap; c1=2*n2/kap; G1,G2=c1*g1,c2*g2_
    m1,m2=comp(G1)/2,comp(G2)/2; M=m1+m2
    if M==0: return None
    assert nu(G1)+nu(br(G1,G2))/2==0 and nu(G1+G2)==0
    # force balance -> z0 and phi2-phi1
    B1,B2=tr(G1,ym),tr(G2,ym); BZ=tr(br(G1,G2),Fm)
    s=lambda x: sp.Rational(int(x.p),int(x.q))
    z0=s((B1-B2)/(B1+B2))/2; assert z0==s((m1-m2)/M)/2
    dA=lambda z: 2*(z-z0)
    # F1 = B1*A'(z1)*1 + d/dz(1/r2)|_1 * [tr(G1,c2)+tr(c1,G2)] = 0 ;  c_i=phi_i [G_i,F]
    #  tr(G1,[G2,F])=tr([G1,G2],F)=BZ ; tr([G1,F],G2)=-BZ ; d/dz(1/r2) at z=1/2 is -1
    dphi=s(B1)*dA(sp.Rational(1,2))/s(BZ)          # phi2-phi1
    # unknowns: phi1, b1..b2(8), D1,D2(8), k0,k1(8), dz1,dz2, xi0^(1),xi0^(2) (8)
    names=['phi1']+['b%d%d'%(i,j) for i in (1,2) for j in range(4)]+['D%d%d'%(i,j) for i in (1,2) for j in range(4)]+['k%d%d'%(i,j) for i in (0,1) for j in range(4)]+['dz1','dz2']+['x%d%d'%(i,j) for i in (1,2) for j in range(4)]
    nU=len(names)+1; ix={n:i for i,n in enumerate(names)}; one=nU-1
    # linear-in-unknown Lie algebra valued objects: dict idx->matrix
    def L(*t):
        o={}
        for coef,ob in t:
            for i,X in ob.items(): o[i]=o.get(i,zero)+Q(coef)*X if not isinstance(coef,fmpq) else o.get(i,zero)+coef*X
        return o
    ad=lambda A,ob: {i:br(A,X) for i,X in ob.items()}
    c1o={ix['phi1']:br(G1,Fm)}; c2o={ix['phi1']:br(G2,Fm),one:Q(dphi)*br(G2,Fm)}
    # harmonic pieces of X_-:  y_-(A2-2 z0 z + z0^2) + c1 u + c2 v
    Xm={'A':{one:ym},'z':{one:Q(-2*z0)*ym},'1':{one:Q(z0**2-0)*ym},'u':c1o,'v':c2o}
    # note A2 = z^2-rho^2/2 about the midpoint; (z-z0)^2-rho^2/2 = A2-2 z0 z+z0^2
    fn={'A':poiss.A2,'z':poiss.z,'1':poiss.one,'u':poiss.u,'v':poiss.v}
    terms=[]   # (name, scalar function, coefficient object) for X_+
    G12=br(G1,G2); q=Fq(1,4)
    for nm,ob in Xm.items():
        for key,cf in (('uu',ad(G1,ad(G1,ob))),('vv',ad(G2,ad(G2,ob))),('uv',L((1,ad(G1,ad(G2,ob))),(1,ad(G2,ad(G1,ob))))),('w',ad(G12,ob))):
            if Gs[nm,key]: terms.append((nm+key,Gs[nm,key],L((q,cf))))
    for nm,ob in (('A',{one:yp}),('z',{one:Q(-2*z0)*yp}),('1',{one:Q(z0**2)*yp})): terms.append((nm,fn[nm],ob))
    vec=lambda pre: {ix[pre+str(j)]:Pp[j] for j in range(4)}
    terms+=[('u',poiss.u,vec('b1')),('v',poiss.v,vec('b2')),('d1',dip1(),vec('D1')),('d2',dip2(),vec('D2')),('1',fn['1'],vec('k0')),('z',poiss.z,vec('k1'))]
    eqs=[]
    def eq(ob,idx=range(14)):
        M_=[co(ob.get(i,zero)) for i in range(nU)]
        for a in idx: eqs.append([M_[i][a] for i in range(nU)])
    def coef_inf(key):
        o={}
        for nm,G,ob in terms:
            if (nm,'i',z0) not in LOC: LOC[nm,'i',z0]=infty(G,z0)
            x=LOC[nm,'i',z0].get(key,0)
            if x!=0: o=L((1,o),(x,ob))
        return o
    def coef_loc(cen,key,T=terms):
        o={}
        for nm,G,ob in T:
            x=Lc(nm,G,cen).get(key,0)
            if x!=0: o=L((1,o),(x,ob))
        return o
    Tm=[(nm,fn[nm],ob) for nm,ob in Xm.items()]
    # infinity: X_+ = y_+ r^2 Legendre quadrupole + (no r P_l beyond, no constant)
    chk=coef_inf((2,2)); assert all((X==zero if i!=one else X==yp) for i,X in chk.items())
    for key in ((1,1),(0,0)): eq(coef_inf(key))
    dQ={}
    for cen,Gi,Gj,sgn in ((1,G1,G2,-1),(2,G2,G1,1)):
        phi={ix['phi1']:Fm} if cen==1 else {ix['phi1']:Fm,one:Q(dphi)*Fm}
        n=Gj; gr=Fq(sgn)*Gj       # n_i=Gj/d ; d/dz (1/r_j) at centre i
        Xm0=coef_loc(cen,(0,0),Tm); xim=L((Fq(1,2),Xm0),(Fq(-1,2),ad(n,phi)))
        xi0={ix['x%d%d'%(cen,j)]:g0[j] for j in range(4)}
        dz={ix['dz%d'%cen]:Gi}
        a3=lambda A,B,C,ob: ad(A,ad(B,ad(C,ob)))
        # pole orders
        eq(coef_loc(cen,(-3,0)))
        eq(L((1,coef_loc(cen,(-2,0))),(Fq(-1,4),ad(Gi,ad(Gi,xim))),(Fq(-1,24),L((1,a3(Gi,Gi,n,phi)),(1,a3(Gi,n,Gi,phi)),(1,a3(n,Gi,Gi,phi))))))
        eq(L((1,coef_loc(cen,(-2,1))),(-1,dz)))
        eq(L((1,coef_loc(cen,(-1,0))),(-1,ad(Gi,xi0)),(Fq(-1,4),L((1,ad(Gi,ad(n,xim))),(1,ad(n,ad(Gi,xim))))),(Fq(-1,24),L((1,a3(Gi,n,n,phi)),(1,a3(n,Gi,n,phi)),(1,a3(n,n,Gi,phi))))))
        # xi_1 from the constant
        c0=L((1,coef_loc(cen,(0,0))),(-1,ad(n,xi0)),(Fq(-1,4),ad(n,ad(n,xim))),(Fq(-1,24),a3(n,n,n,phi)),(1,{ix['dz%d'%cen]:gr}))
        xip=L((Fq(1,2),c0)); xi=L((1,phi),(1,xim),(1,xi0),(1,xip))
        Qi=Gi+Fq(1,2)*br(Gi,Gj); dQ[cen]=ad(Qi,xi); eq(dQ[cen],range(9,14))
    row=[Fq(0)]*nU; row[ix['dz1']]=m1; row[ix['dz2']]=m2; eqs.append(row)      # centre of mass fixed
    return dict(eqs=eqs,names=names,terms=terms,Tm=Tm,z0=z0,M=s(M),m1=s(m1),m2=s(m2),nU=nU,G=(G1,G2),dphi=dphi)
