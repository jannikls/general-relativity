# Re-evaluate the whole certificate at requested precision.
# 256-bit Arb certificate, three-rod (l,m)=(2,2) response. Units: outer half-length 1, ends -1,-1/3,1/3,1; spheroidal x=1+mu^2, y.
# Trial Phi = (1-y^2) P, P = x^2-1+kap+ sum c_i h_i/x^2 (flip-even, so its own tail is 0).  half-domain y in [0,1].
#   K >= -(3/8) FP int Phi (-L Phi + 4G/(1-y^2) Phi)  =: K_lo ,   K <= K_lo + (3/8) int res^2 (1-y^2)/(4G)
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys, json, time
from flint import arb, acb, acb_series, ctx, fmpq
ctx.prec=int(sys.argv[3]); T0=time.time()
kind=sys.argv[1]; C=[(tuple(n),fmpq(int(v),2**40)) for n,v in json.load(open('data/c3_%s.json'%kind))]
EX={(0,1):1,(1,2):1,(2,3):1,(0,3):1} if kind=='dist' else {(0,1):1,(1,2):2,(2,3):1,(0,3):2,(0,2):-1,(1,3):-1}
q=[fmpq(-1),fmpq(-1,3),fmpq(1,3),fmpq(1)]; kap=sum((v*(q[i]-q[j])**2 for (i,j),v in EX.items()),fmpq(0))/12
dd=lambda i,j: abs_(q[i]-q[j]);  abs_=lambda r: r if r>=0 else -r
nmax=max(sum(n) for n,_ in C); b3=fmpq(1,3)
def csqrt(z):
    """tight principal square root of a complex ball; refuses balls that touch (-oo,0], so finite output also certifies analyticity"""
    if not isinstance(z,acb): return z.sqrt()
    m=z.mid(); d=z-m; r=(d.real.abs_upper()+d.imag.abs_upper()).abs_upper()
    if not (m.real>r or abs(m.imag)>r): raise ValueError('cut')
    q=m.sqrt(); e=(r/q.real.abs_lower()).abs_upper(); return q+acb(arb(0,e),arb(0,e))
def trial(blocks,W1,B,Y,eta,zero):
    """blocks: tuples (f, D1 f, D2 f, L f) of s^2, S, T ; W1 weight of D1D1 ; eta factor.  returns sum c h and scaled L of (1-y^2) s^2 sum c h, and P-part"""
    def mul(p,r): return (p[0]*r[0],p[1]*r[0]+p[0]*r[1],p[2]*r[0]+p[0]*r[2],p[0]*r[3]+r[0]*p[3]+2*eta*(W1*p[1]*r[1]+B*p[2]*r[2]))
    s2,S,T=blocks; one=(zero+1,zero,zero,zero); y2=(Y*Y,zero,2*Y,eta*(2*B-4*Y*Y)); w=(B,zero,-2*Y,eta*(-2*B+4*Y*Y))
    def pows(f):
        o=[one,f]
        while len(o)<=nmax: o.append(mul(o[-1],f))
        return o
    PolyLeft,PolyRight,P3=pows(s2),pows(y2),pows(S); P4=[one,T]; c1={}; c2={}; inner={}
    for (k,i,j,l),c in C:
        if (j,l) not in c2: c2[j,l]=mul(P3[j],P4[l])
        inner.setdefault((j,l),[]).append((k,i,c))
    tot=[zero]*4
    for (j,l),L in inner.items():
        a=[zero]*4
        for k,i,c in L:
            if (k,i) not in c1: c1[k,i]=mul(PolyLeft[k],PolyRight[i])
            a=[u+c*v for u,v in zip(a,c1[k,i])]
        t=mul(tuple(a),c2[j,l]); tot=[u+v for u,v in zip(tot,t)]
    h=mul(tuple(tot),s2); f=mul(h,w); return h[0],f[3]
def inner(eta,a,b,form,hy=None):
    """everything at mu=eta a, y=1/3+eta b ; returns P=Phi/(1-y^2), rhat parts (Lhat, Ghat^2), B, Phi"""
    mu2=eta*eta*a*a; X=1+mu2; Y=b3+eta*b; B=1-Y*Y; R0=X+Y; R3=X-Y
    S2=csqrt(a*a*(2+mu2-2*Y/3)+b*b); RLeft=csqrt((X*X-1)+(Y+b3)**2+2*Y*mu2/3) ; R2=eta*S2; Q=X*X-Y*Y; s=1/X; At=a*a*(2+mu2)
    w3=eta*a*a-b; w0=eta*a*a+b; w1=(eta*a*a*(2+mu2+2*Y/3)+b*(fmpq(4,3)+eta*b))/(RLeft+fmpq(2,3)); z=X*0
    bs2=(s*s,-2*s**3*eta,z,eta*(6*(X*X-1)*s**4-4*s*s))          # L(x^-2)=6(x^2-1)/x^4-4/x^2
    s1=(s,-s*s*eta,z,eta*(2*(X*X-1)*s**3-2*s))
    rLeft=(RLeft,eta*(X+b3*Y)/RLeft,(Y+b3*X)/RLeft,eta*2*Q/RLeft); r2=(R2,(X-b3*Y)/S2,(b-eta*a*a/3)/S2,2*Q/S2)
    def mul(p,r): return (p[0]*r[0],p[1]*r[0]+p[0]*r[1],p[2]*r[0]+p[0]*r[2],p[0]*r[3]+r[0]*p[3]+2*eta*(At*p[1]*r[1]+B*p[2]*r[2]))
    S=mul(tuple(u+v for u,v in zip(rLeft,r2)),s1); T=mul(mul(rLeft,r2),bs2)
    h,Lt=trial((bs2,S,T),At,B,Y,eta,z)
    P=X*X-1+kap+h; Lh=eta*(4*Q-2*kap*B+4*kap*Y*Y)+Lt
    # Ghat = eta G as a product of square roots of simple factors (all positive on the real domain, so the branch is the principal one)
    dictR=[R0,RLeft,R2,R3]; ww={0:w0,1:w1,3:w3}; c=csqrt; sR=[None]*4; sS=c(S2)
    def rt(i):
        if sR[i] is None: sR[i]=c(dictR[i])
        return sR[i]
    def smw(i): return a*a*(1+Y)*fmpq(4,3)/(S2+w3) if (i==3 and acb(w3).mid().real>0) else S2-ww[i]     # S2^2-w3^2=(4/3)a^2(1+Y)
    def dif(i,j): return ((q[i]**2-q[j]**2)-2*X*Y*(q[i]-q[j]))/(dictR[i]+dictR[j])                         # R_i-R_j
    F1=lambda i,j: c(dictR[i]+dictR[j]+dd(i,j))*c(dictR[i]+dictR[j]-dd(i,j))/(2*rt(i)*rt(j))
    F1_2=lambda i: c(ww[i]+S2)*c(dictR[i]+R2+dd(i,2))/(2*rt(i)*sS)
    bar2=lambda i: dd(i,2)/(rt(i)*sS*c(smw(i))*c(dd(i,2)+dif(i,2)))
    bar=lambda i,j: dd(i,j)/(rt(i)*rt(j)*c(dd(i,j)-dif(i,j))*c(dd(i,j)+dif(i,j)))
    if form!='C': c01=c(1-(dd(0,1)**2-dif(0,1)**2)/(4*R0*RLeft))      # tight form; rod 01 is never touched
    if form=='A':       # y>=1/3 side or off the rods: pairs containing rod 23 in second form
        if kind=='dist': G=c01*F1_2(1)*bar2(3)*c(B)*c(X-Y)*c(X+Y)
        else:           # c01 F1_2(1)^2 bar2(3)/(F1_2(0) bar(1,3)) with common factors cancelled
            G=c01*(w1+S2)*(RLeft+R2+dd(1,2))*rt(0)*dd(3,2)*c(dd(1,3)-dif(1,3))*c(dd(1,3)+dif(1,3))/(2*dd(1,3)*rt(1)*S2*c(w0+S2)*c(R0+R2+dd(0,2))*c(smw(3))*c(dd(3,2)+dif(3,2)))
    elif form=='C':     # away from all rods (eta=1): cos^2(theta_ij/2) = 1-(d^2-(R_i-R_j)^2)/(4 R_i R_j), tight for large x
        G=X*0+1
        for (i,j),v in EX.items():
            v=v-2 if (i,j)==(0,3) else v
            if v: cs=c(1-(dd(i,j)**2-dif(i,j)**2)/(4*dictR[i]*dictR[j])); G=G*cs**v if v>0 else G/cs**(-v)
    elif form=='B':     # rod 12 side
        if kind=='dist': G=c01*F1_2(3)*bar2(1)*c(B)*c(X-Y)*c(X+Y)
        else:           # c01 F1_2(3) bar2(1)^2/(bar2(0) bar(1,3))
            smw0=a*a*(1-Y)*fmpq(8,3)/(S2+w0) if acb(w0).mid().real>0 else S2-w0
            G=c01*c(w3+S2)*c(R3+R2+dd(3,2))*dd(1,2)**2*rt(0)*c(smw0)*c(dd(0,2)+dif(0,2))*c(dd(1,3)-dif(1,3))*c(dd(1,3)+dif(1,3))/(2*rt(1)*S2*(S2-w1)*(dd(1,2)+dif(1,2))*dd(0,2)*dd(1,3))
    else:               # near the outer axis y=1 (eta=1): ratio c(q,3)/c(0,3)
        def rat(k,qq):
            Rq=dictR[k]; N=2*X*Y-X+Y-1-qq; return c(1+Y)*c(X+Y)*(Rq+R3)*c(Rq+N)/(rt(k)*c(2*(X+1))*c(2*X*Y-1-qq)*c(Rq+R3+2*X*Y-1-qq))
        G=c01*F1_2(1)*rat(2,b3) if kind=='dist' else c01*F1_2(1)**2/F1_2(0)*rat(2,b3)/rat(1,-b3)
    return P,Lh,G,B
def HH(x,y,q_): return 2*(x+1)*(2*x*y-1-q_)          # (R_q^2-N^2)/(1-y), checked in hh.py
def dens(eta,a,b,form,jac):
    """real densities: returns (I1,I2) already multiplied by 2 mu dmu ddelta -> 2 a * jac * eta^k"""
    P,Lh,G,B=inner(eta,a,b,form); r=-Lh+4*G*P
    return 2*a*jac*eta*B*P*r, 2*a*jac*r*r*B/(4*G)       # joint boxes: jac includes one eta (Duffy) ; k handled by caller
# regions: name -> (map (s,t) in [0,1]^2 -> eta,a,b, form, jac)   I1: Phi*(rhat/eta)*2 eta a*(m0 d eta) = 2 a m0 d eta Phi rhat ; I2: 2 a m0 d rhat^2 B/(4 Ghat)
m0=fmpq(3,5); d=b3
def R_T1(lo,hi): return lambda e,v:(e,m0+0*v,d*(lo+(hi-lo)*v),'A',m0*d*(hi-lo))
def box(m1,m2,y1,y2,form): return lambda s,t:(None,m1+(m2-m1)*s,(y1-b3)+(y2-y1)*t,form,(m2-m1)*(y2-y1))
Rg={}
for n_,(lo,hi) in enumerate(((fmpq(-1),fmpq(-1,2)),(fmpq(-1,2),fmpq(0)),(fmpq(0),fmpq(1,2)),(fmpq(1,2),fmpq(1)))): Rg['T1%d'%n_]=(R_T1(lo,hi),1)
Rg['T+a']=(lambda e,u:(e,m0*u/2,d+0*u,'A',m0*d/2),1); Rg['T+b']=(lambda e,u:(e,m0*(1+u)/2,d+0*u,'A',m0*d/2),1)
Rg['T-a']=(lambda e,u:(e,m0*u/2,-d+0*u,'B',m0*d/2),1); Rg['T-b']=(lambda e,u:(e,m0*(1+u)/2,-d+0*u,'B',m0*d/2),1)
z0=fmpq(0)
for k,(a1,a2) in enumerate(((z0,m0/2),(m0/2,m0))):
    Rg['J2%d'%k]=(box(a1,a2,fmpq(2,3),fmpq(17,20),'A'),0); Rg['J2h%d'%k]=(box(a1,a2,fmpq(17,20),fmpq(1),'H'),0)
for k,(a1,a2) in enumerate(((m0,fmpq(9,10)),(fmpq(9,10),fmpq(13,10)),(fmpq(13,10),fmpq(17,10)),(fmpq(17,10),fmpq(11,5)))):
    for l,(y1,y2) in enumerate(((z0,fmpq(1,3)),(fmpq(1,3),fmpq(2,3)),(fmpq(2,3),fmpq(17,20)))): Rg['J3%d%d'%(k,l)]=(box(a1,a2,y1,y2,'C'),0)
    Rg['J3%dh'%k]=(box(a1,a2,fmpq(17,20),fmpq(1),'H'),0)
def _sub(rg,i,j):      # quarter boxes of the unit square of a region (Jacobian 1/4)
    m,jt=Rg[rg]; h=fmpq(1,2)
    def mm(s,t):
        e,a,b,form,jac=m((s+i)*h,(t+j)*h); return (e,a,b,form,jac/4)
    return mm,jt
for rg_ in list(Rg):
    for i_ in (0,1):
        for j_ in (0,1): Rg['%s/%d%d'%(rg_,i_,j_)]=_sub(rg_,i_,j_)
def f2(rg,s,t):
    m,joint=Rg[rg]; eta,a,b,form,jac=m(s,t)
    if eta is None: eta=a*0+1
    I1,I2=dens(eta,a,b,form,jac)      # generic boxes: eta=1, factor 2 mu dmu ddelta = 2 a jac : same expression
    return I1,(I2*eta if joint else I2)      # joint (Duffy) boxes: 2 mu dmu ddelta = 2 a jac eta^2, res^2/G ~ 1/eta
def nodes(n): 
    o=[]
    for k in range(n):
        x,w=arb.legendre_p_root(n,k,weight=True); o.append(((1+x)/2,w/2))
    return o
def sup(fun,n1=24,n2=6,maxdepth=6,budget=60000,thr=10**8):
    """rigorous sup of |fun_1|,|fun_2| over theta in [0,pi], y in [0,1] (conjugation symmetry), adaptive 2x2 bisection"""
    m1=m2=arb(0); st=[(fmpq(2*i+1,2*n1),fmpq(1,2*n1),fmpq(2*j+1,2*n2),fmpq(1,2*n2),0) for i in range(n1) for j in range(n2)]; cnt=0
    while st:
        c1,h1,c2,h2,dp=st.pop(); cnt+=1
        if cnt>budget: return None
        good=False
        try:
            a,b=fun(arb(c1,h1*fmpq(1001,1000))*arb.pi(),arb(c2,h2*fmpq(1001,1000))); A,Bb=abs(a),abs(b); good=bool(A.is_finite() and Bb.is_finite())
        except (ZeroDivisionError,ValueError): pass
        if good and (A<thr and Bb<thr or dp>=maxdepth): m1=m1.max(A.abs_upper()); m2=m2.max(Bb.abs_upper())
        elif dp>=maxdepth: return None
        else: st+=[(c1+e1*h1/2,h1/2,c2+e2*h2/2,h2/2,dp+1) for e1 in (-1,1) for e2 in (-1,1)]
    return m1,m2
def sup3(rg,var,r,budget=40000,thr=10**8):
    """rigorous sup of |f1|,|f2| over the rectangle [1/2-A,1/2+A] x [0,Bh]i that contains the (upper half) Bernstein ellipse, and all real yb in [0,1].
    Finite values with csqrt imply that the integrand is analytic in the whole rectangle (denominators and radicands stay off 0)."""
    r=fmpq(int(r*1000),1000); A=(r+1/r)/4; Bh=(r-1/r)/4; f=fmpq(1001,1000); m1=m2=arb(0); cnt=0; n=(26,5,24)
    st=[tuple((fmpq(2*i+1,2*k),fmpq(1,2*k)) for i,k in zip(ix,n)) for ix in __import__('itertools').product(*map(range,n))]
    while st:
        c=st.pop(); cnt+=1
        if cnt+len(st)>budget: return None
        (u,hu),(v,hv),(y,hy)=c; zc=acb(arb(fmpq(1,2)-A+2*A*u,2*A*hu*f),arb(Bh*v,Bh*hv*f)); yb=acb(arb(y,hy*f))
        try:
            a,b=f2(rg,*((zc,yb) if var==0 else (yb,zc))); P,Q=abs(a),abs(b); ok=bool(P.is_finite() and Q.is_finite() and P<thr and Q<thr)
        except (ZeroDivisionError,ValueError): ok=False
        if ok: m1=m1.max(P.abs_upper()); m2=m2.max(Q.abs_upper())
        else:
            if min(hu,hv*fmpq(1,5),hy)<fmpq(1,3000): return None
            w=[2*A*hu,Bh*hv,hy]; i=w.index(max(w)); st+=[c[:i]+((c[i][0]+e*c[i][1]/2,c[i][1]/2),)+c[i+1:] for e in (-1,1)]
    return m1,m2
def region(rg,rho=1.28,tol=1e-12):
    import math
    # Bernstein ellipse sup bounds first; ellipse for [0,1]: centre 1/2, semi axes (r+-1/r)/4 ; then choose the number n of nodes
    ctx.prec=int(sys.argv[3]); M=[]
    for var in (0,1):
        r=rho
        while True:
            m=sup3(rg,var,r)
            if m is not None: break
            r=1+(r-1)*.75
            if r<1.08: raise SystemExit('region %s var %d: no ellipse'%(rg,var))
        M.append((r,m))
    ctx.prec=int(sys.argv[3])
    n=max(int(math.log(max(1.,float(max(m[0],m[1]).abs_upper())/tol)*4/(r-1))/(2*math.log(r)))+2 for r,m in M); N=nodes(n); s1=arb(0); s2=arb(0)
    for x,w in N:
        for y,v in N:
            a,b=f2(rg,acb(x),acb(y)); s1+=a.real*w*v; s2+=b.real*w*v
    e=[arb(0),arb(0)]
    for r,m in M:
        rr=arb(fmpq(int(r*1000),1000)); c=arb(4)*rr**(-2*n)/(1-1/rr)
        for i in (0,1): e[i]+=c*m[i]
    return s1+arb(0,e[0].abs_upper()),s2+arb(0,e[1].abs_upper()),[n]+[(r,'%.1e'%float(max(m[0],m[1]).abs_upper())) for r,m in M]
def outer(K=56,n=60):
    """x>X0=1+(11/5)^2=146/25: power series in s=1/x at 0, exact in y by Gauss-Legendre, Cauchy tail on |s|=1/3"""
    def ser(sv,yv,isser):
        Y=yv; s=sv; z=s*0; one=z+1; B=one*(1-Y*Y); W1=1-s*s
        def rr(b): u=1+2*b*Y*s+(Y*Y-1+b*b)*s*s; return u.sqrt() if isser else csqrt(u)
        polyLeft,polyRight=rr(b3),rr(-b3)
        def blk(p,b): return (p,(1+b*Y*s)/p-p,s*(Y*s+b)/p,2*(1-Y*Y*s*s)/p-2*p*s*s-2*(1-s*s)*(1+b*Y*s)/p)
        def mul(p,r): return (p[0]*r[0],p[1]*r[0]+p[0]*r[1],p[2]*r[0]+p[0]*r[2],p[0]*r[3]+r[0]*p[3]+2*(W1*p[1]*r[1]+B*p[2]*r[2]))
        rLeft,r2=blk(polyLeft,b3),blk(polyRight,-b3); S=tuple(u+v for u,v in zip(rLeft,r2)); T=mul(rLeft,r2); bs2=(s*s,-2*s*s,z,2*s*s-6*s**4)
        h,Lt=trial((bs2,S,T),W1,B,one*Y,1,z)
        Pt=(1-s*s)+kap*s*s+s*s*h; L=4*(1-Y*Y*s*s)+s*s*(-2*kap*B+4*kap*Y*Y)+s*s*Lt
        rs=[1+Y*s,polyLeft,polyRight,1-Y*s]; c2=lambda i,j: ((rs[i]+rs[j])**2-dd(i,j)**2*s*s)/(4*rs[i]*rs[j]); G2=one
        for (i,j),v in EX.items():
            v=v-2 if (i,j)==(0,3) else v
            for _ in range(abs(v)): G2=G2*c2(i,j) if v>0 else G2/c2(i,j)
        return Pt,L,G2,B
    ctx.cap=K+10; f=[arb(0)]*(K+6); g=[arb(0)]*(K+6); chk=True
    for x,w in nodes(n):
        s=acb_series([0,1]); Pt,L,G2,B=ser(s,acb(x),True); G=G2.sqrt(); r=-L+4*G*Pt; rc=[r[k] for k in range(K+9)]
        for k in range(4): chk&=bool(rc[k].contains(0))          # vanish identically (choice of kap, flip parity)
        r4=acb_series(rc[4:]); I1=B*Pt*r4; I2=r4*r4*B/(4*G)
        for k in range(K): f[k]+=(I1[k]).real*w; g[k]+=(I2[k]).real*w     # I1=sum f_k s^k, I2=s^4 sum g_k s^k
    s0=arb(fmpq(25,146)); rho=arb(1)/3
    def pt(th,yb):
        Pt,L,G2,B=ser(acb(rho*th.cos(),rho*th.sin()),acb(yb),False); aG=abs(G2).sqrt(); r=abs(L)+4*aG*abs(Pt); return abs(B)*abs(Pt)*r/rho**4, r*r*abs(B)/(4*aG)/rho**8
    m1,m2=sup(pt,maxdepth=7,thr=10**10)
    F=-f[0]/s0+sum((f[k]*s0**(k-1)/(k-1) for k in range(2,K)),arb(0)); assert f[1].contains(0)
    G_=sum((g[k]*s0**(k+3)/(k+3) for k in range(K)),arb(0)); q_=s0/rho
    F+=arb(0,(m1*q_**K/(1-q_)/s0).abs_upper()); G_+=arb(0,(m2*q_**K/(1-q_)*s0**3).abs_upper())
    return F,G_,f[0],chk
if __name__=='__main__':
    todo=sys.argv[2].split(','); out={}
    for rg in todo:
        if rg=='outer':
            F,G_,c0,chk=outer(); assert chk; print(kind,'outer',F.str(20),G_.str(8),'c0',c0.str(20),'low orders vanish',chk,'t %.0fs'%(time.time()-T0),flush=True); out[rg]=(F,G_)
        else:
            a,b,u=region(rg); print(kind,rg,a.str(20),b.str(8),'rho',u,'t %.0fs'%(time.time()-T0),flush=True); out[rg]=(a,b)
    json.dump({k:[v[0].str(60),v[1].str(60)] for k,v in out.items()},open('res'+sys.argv[3]+'/n_%s_%s.json'%(kind,todo[0].replace('/','_')),'w'))
