# Kerr-Newman m=0 coupled system: independent radial (r) and transform-space (x) scattering, python-flint acb
from flint import acb, arb, ctx, fmpq
import sys, math
ctx.prec=256
I=acb(0,1)
def q(s):
    s=str(s)
    if "/" in s: n,d=s.split("/"); return arb(fmpq(int(n),int(d)))
    return arb(s) if "." in s else arb(int(s))
def params(a,Q):
    D=1-Q*Q; k=1-a*a-Q*Q
    return dict(D=D,k=k,be=2*Q*Q/D,b=2*Q/D,C=3/(2*Q),rp=1+k.sqrt(),B=(1+k.sqrt())**2+a*a)
def Nconst(a,Q,w,l):
    p=params(a,Q); C=p['C']; B=(a*p['b']*w)**2; X=l*l-B; g=1/Q-2*Q
    return (l-C)**2*(X-C*C+2)**2-B*(X*X-(2*C*C-g*g)*X-g*(3/Q**2-2)*l+arb(117)/16/Q**4-3/Q**2-3)
def taylor_sys(al,De,h,ga,w0,s0,step,nmax,tol):
    # w'=al s ; De s' = -h s + ga w ; al,ga linear, De,h quadratic coefficient lists at expansion point
    w=[w0]; s=[s0]; pw=acb(1); W=w0; S=s0; small=0
    for n in range(nmax):
        w1=(al[0]*s[n]+(al[1]*s[n-1] if n else 0))/(n+1)
        r=ga[0]*w[n]+(ga[1]*w[n-1] if n else 0)-h[0]*s[n]
        if n>=1: r=r-h[1]*s[n-1]-De[1]*n*s[n]
        if n>=2: r=r-h[2]*s[n-2]-De[2]*(n-1)*s[n-1]
        s1=r/(De[0]*(n+1)); w.append(w1); s.append(s1)
        pw=pw*step; W=W+w1*pw; S=S+s1*pw
        if float(abs(w1*pw).mid())<tol*float(abs(W).mid()) and float(abs(s1*pw).mid())<tol*float(abs(S).mid()): small+=1
        else: small=0
        if small>5: break
    return W,S
def shift(c,x):  # polynomial coefficients re-centred
    n=len(c); o=list(c)
    for i in range(n):
        for j in range(n-2,i-1,-1): o[j]=o[j]+x*o[j+1]
    return o
MM=[0]
def rpolys(a,Q,w,l,ep):
    p=params(a,Q); b=p['b'];be=p['be'];C=p['C']
    De=[acb(a*a+Q*Q),acb(-2),acb(1)]
    al=[acb(ep*b*w*Q*Q,C+ep*l),acb(-ep*b*w)]; ga=[acb(ep*b*w*Q*Q,C-ep*l),acb(-ep*b*w)]
    K=[a*MM[0]-w*a*a,arb(0),-w]
    Kt=[K[0]-be*w*De[0].real,K[1]-be*w*De[1].real,K[2]-be*w]
    c=arb(1-3*ep)/2
    h=[acb(c*(-2),2*Kt[0]),acb(c*2,2*Kt[1]),acb(0,2*Kt[2])]
    return p,De,al,ga,h
def mid(z): return acb(z.real.mid(),z.imag.mid())
def horizon_solution(a,Q,w,l,ep,R):
    p,De,al,ga,h=rpolys(a,Q,w,l,ep); rp=p['rp']; s0=2*p['k'].sqrt()
    A=shift(al,rp);G=shift(ga,rp);H=shift(h,rp)
    W=[acb(1)];S=[];rho=s0/8
    N=300
    for n in range(N):
        t=G[0]*W[n]+(G[1]*W[n-1] if n else 0)
        if n>=1: t=t-H[1]*S[n-1]-(n-1)*S[n-1]
        if n>=2: t=t-H[2]*S[n-2]
        S.append(t/(s0*n+H[0]))
        W.append((A[0]*S[n]+(A[1]*S[n-1] if n else 0))/(n+1))
        W[-1],S[-1]=mid(W[-1]),mid(S[-1])
    pw=acb(1);ww=acb(0);ss=acb(0)
    for n in range(N): ww+=W[n]*pw; ss+=S[n]*pw; pw*=rho
    r=rp+rho; ww,ss=mid(ww),mid(ss)
    while float(r.mid())<float(R.mid())*(1-1e-15):
        d=r-rp; st=d*arb("0.32"); cap=6/(w*(2+p['be']))
        if float((st-cap).mid())>0: st=cap.mid()
        if float((r+st-R).mid())>0: st=R-r
        A=shift(al,r);G=shift(ga,r);H=shift(h,r);E=shift(De,r)
        ww,ss=taylor_sys(A,E,H,G,ww,ss,st,1500,1e-95); ww=mid(ww); ss=mid(ss)
        r=(r+st).mid()
    return ww,ss
def asym(a,Q,w,l,ep,kind,R,nterm=140):
    p,De,al,ga,h=rpolys(a,Q,w,l,ep); be=p['be']
    ik=I*w*(be+2) if kind=="out" else I*w*be
    # powers: solve l.M1(1).x0=0 for p
    M0=[[ik,-al[1]],[-ga[1],ik+h[2]]]
    x0=[acb(1),ik/al[1]]; L=[ga[1]/ik,acb(1)]   # left null: L1*ik - ga1 =0
    if not (float(abs(L[0]*M0[0][1]+M0[1][1]).mid())<1e-60):
        raise AssertionError("dispersion")
    def M1(j,p_): return [[p_-j+1,-al[0]],[-ga[0],(p_-j)-2*ik+h[1]]]
    def lm(M): return [L[0]*M[0][0]+L[1]*M[1][0],L[0]*M[0][1]+L[1]*M[1][1]]
    f=lambda p_: (lambda v: v[0]*x0[0]+v[1]*x0[1])(lm(M1(1,p_)))
    f0=f(acb(0)); f1=f(acb(1))-f0; pp=-f0/f1
    xs=[x0]; D0=De[0]
    def low(j): # contribution of x_{j-2},x_{j-3} to Eq_j second row
        t=acb(0)
        if j-2>=0: t+=(-2*(pp-j+1)+D0*ik+h[0])*xs[j-2][1]
        if j-3>=0: t+=D0*(pp-j+2)*xs[j-3][1]
        return t
    best=None; W=acb(1);S=x0[1];pw=acb(1)
    for j in range(1,nterm):
        # row1 Eq_j : ik c - al1 s = -( (p-j+1)c_{j-1} - al0 s_{j-1})
        rhsFirst=-((pp-j+1)*xs[j-1][0]-al[0]*xs[j-1][1])
        v=lm(M1(j+1,pp)); r2=-L[1]*low(j+1)
        det=ik*v[1]+al[1]*v[0]
        c=(rhsFirst*v[1]+al[1]*r2)/det; s=(ik*r2-v[0]*rhsFirst)/det
        c,s=mid(c),mid(s); xs.append([c,s]); pw=pw/R; tc=c*pw
        sz=float(abs(tc).mid())+float(abs(s*pw).mid())
        if best is not None and sz>best*4 and j>10: break
        best=sz; W+=tc;S+=s*pw
    ph=(ik*R).exp()*(pp*acb(R).log()).exp()
    return ph*W,ph/R*S,pp,best
def r_scatter(a,Q,w,l,ep=-1):
    R=(arb(180)+3*abs(l*l-params(a,Q)["C"]**2).sqrt())/w; R=R.mid()
    wH,sH=horizon_solution(a,Q,w,l,ep,R)
    wo,so,po,eo=asym(a,Q,w,l,ep,"out",R); wi,si,pi_,ei=asym(a,Q,w,l,ep,"in",R)
    det=wo*si-so*wi
    Ao=(wH*si-sH*wi)/det; Ai=(wo*sH-so*wH)/det
    return Ai,Ao,po,pi_,max(eo,ei)
# ---------- transform side -------------
def pm(p,r):
    o=[acb(0)]*(len(p)+len(r)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(r): o[i+j]=o[i+j]+x*y
    return o
def padd(*ps):
    n=max(map(len,ps)); return [sum((p[i] for p in ps if i<len(p)),acb(0)) for i in range(n)]
def sc(c,p): return [c*x for x in p]
def x_scatter(a,Q,w,l,ep=-1):
    p=params(a,Q); b=p['b'];be=p['be'];C=p['C'];d=be+2;k=p['k']
    X=[acb(0),acb(1)];Y=[acb(2),acb(1)];T=[acb(d),acb(1)]
    e=3*ep-1; YT=pm(Y,T); XYT=pm(X,YT)
    c2=pm(X,XYT)                                         # x^2 y t
    c1=pm(X,padd(YT,sc(acb(-e),pm(X,T)),sc(acb(-1),pm(X,Y))))
    xF=padd(pm(Y,pm(Y,Y)),sc(acb(-Q*Q),pm(X,pm(Y,Y))),sc(acb(-a*a),pm(X,pm(T,[acb(-be),acb(1)]))))
    c0=padd(pm(T,sc(acb(w*w),xF)),sc(acb(-2*a*MM[0]*w),pm(X,pm(T,T))),sc(acb(C*C-l*l),pm(X,T)),sc(acb(b*(l-ep*C)),X))
    # infinity: U=e^{i kap x} x^p sum c_j x^-j
    ik=I*w*k.sqrt(); Xm=((arb(180)+3*abs(l*l-params(a,Q)["C"]**2).sqrt())/(w*k.sqrt())).mid()
    c2=c2+[acb(0)]*(5-len(c2));c1=c1+[acb(0)]*(5-len(c1));c0=c0+[acb(0)]*(5-len(c0))
    # coefficient of x^{p+4-j}: sum_i [c2_{4-i} (ik^2 c + 2ik(p-m)c x^-1 + (p-m)(p-m-1)c x^-2) ...]
    E=lambda i: c2[4-i]*ik*ik+c1[4-i]*ik+c0[4-i] if 0<=i<=4 else acb(0)
    F1=lambda i: 2*ik*c2[4-i]+c1[4-i] if 0<=i<=4 else acb(0)
    G=lambda i: c2[4-i] if 0<=i<=4 else acb(0)
    if not (float(abs(E(0)).mid())<1e-60):
        raise AssertionError('float(abs(E(0)).mid())<1e-60')
    pp=-E(1)/F1(0)
    cs=[acb(1)];U=acb(1);V=acb(0);pw=acb(1);best=None
    # U = phase*S, U' = phase*( (ik+p/x) S + S')
    S1=acb(0)
    def tm(m,j):  # coefficient multiplying c_m at order x^{p+4-j}, m<=j
        i=j-m; e_=pp-m
        return E(i)+(e_*F1(i-1) if i>=1 else 0)+(e_*(e_-1)*G(i-2) if i>=2 else 0)
    for j in range(2,142):
        m=j-1; r=acb(0)
        for mm in range(max(0,j-6),m): r+=tm(mm,j)*cs[mm]
        c=-r/tm(m,j); cs.append(c); pw=pw/Xm; t=c*pw; sz=float(abs(t).mid())
        if best is not None and sz>4*best and j>10: break
        best=sz; U+=t; S1+=-m*t/Xm
    S=U; Uv=S; Up=(ik+pp/Xm)*S+S1
    # |phase|: x^{Re p}, keep unimodular part dropped
    amp=(acb(pp.real)*acb(Xm).log()).exp(); Uv=Uv*amp;Up=Up*amp
    Jinf=w*k.sqrt()  # P->x^4 for ep=-1, |U|^2 -> x^{2 Re p}=x^{-4}
    x=Xm; xe=arb("0.6")
    def jac(x,U,V,st,tol=1e-95):
        a2=shift(c2,x);a1=shift(c1,x);a0=shift(c0,x)
        u=[U,V];pw=acb(st);Us=U+V*st;Vs=V;small=0
        for n in range(1500):
            r=acb(0)
            for i in range(1,5):
                if n+2-i>=2: r+=a2[i]*(n+2-i)*(n+1-i)*u[n+2-i]
            for i in range(0,5):
                if n+1-i>=1: r+=a1[i]*(n+1-i)*u[n+1-i]
                if n-i>=0: r+=a0[i]*u[n-i]
            nu=-r/(a2[0]*(n+2)*(n+1)); u.append(nu)
            Vs+=(n+2)*nu*pw; pw=pw*st; Us+=nu*pw
            small=small+1 if float(abs(nu*pw).mid())<tol*float(abs(Us).mid()) and float(abs((n+2)*nu*pw).mid())<tol*float(abs(Vs*st).mid()) else 0
            if small>6: break
        return mid(Us),mid(Vs)
    while float((x-xe).mid())>1e-20:
        st=-x*arb("0.32"); cap=6/(w*k.sqrt())
        if float((st+cap).mid())<0: st=-cap.mid()
        if float((x+st-xe).mid())<0: st=xe-x
        Uv,Up=jac(x,Uv,Up,st); x=(x+st).mid()
    # Frobenius at 0: exponents +-2iw
    def frob(s):
        u=[acb(1)]
        f=lambda e_,i: (e_*(e_-1)*c2[2+i] if 2+i<5 else acb(0))+(e_*c1[1+i] if 1+i<5 else acb(0))+(c0[i] if i<5 else acb(0))
        if not (float(abs(f(s,0)).mid())<1e-60):
            raise AssertionError('float(abs(f(s,0)).mid())<1e-60')
        for n in range(1,420):
            r=acb(0)
            for i in range(1,min(n,4)+1): r+=f(s+n-i,i)*u[n-i]
            u.append(-r/f(s+n,0))
        ph=(s*acb(x).log()).exp(); A=acb(0);B=acb(0);pw=acb(1)
        for n,c in enumerate(u): A+=c*pw; B+=(s+n)*c*pw; pw=pw*x
        return ph*A,ph*B/x
    Ui,Vi=frob(2*I*w); Uo,Vo=frob(-2*I*w)
    det=Ui*Vo-Vi*Uo; be_=(Uv*Vo-Up*Uo)/det; al_=(Ui*Up-Vi*Uv)/det
    J0=(arb(2)**(-e))/d*2*w*(abs(be_)**2-abs(al_)**2)
    Jin=(arb(2)**(-e))/d*2*w*abs(be_)**2
    return dict(Tx=Jinf/Jin, Jcheck=(J0-Jinf)/Jin, best=best)
def ident(a,Q,w,l,m=0):
    MM[0]=m
    p=params(a,Q); k=p['k'];D=p['D'];B=p['B']; pi=arb.pi()
    Ai,Ao,po,pin,err=r_scatter(a,Q,w,l)
    xi=(w*B-a*m)/k.sqrt()
    H=8*k.sqrt()**3*xi*(1+xi**2); IN=8*D*w**3*abs(Ai)**2
    cc=2*Q*Q*w*w+Nconst(a,Q,w,l)/8
    OUT=D/(Q*Q*w**3)*cc*abs(Ao)**2
    Tph=H/IN
    x=x_scatter(a,Q,w,l)
    ratio=(1-(-8*pi*w).exp())/(1-(-2*pi*xi).exp())
    return dict(flux=(H+OUT)/IN-1,Tph=Tph,Tx=x['Tx'],thermal=x['Tx']/(Tph*ratio)-1,ratio=ratio,Jx=x['Jcheck'],cc=cc,N=Nconst(a,Q,w,l),po=po,pin=pin,err=(err,x['best']),Ai=abs(Ai),wr=abs(Ai)**2*D*w*w/(B*(k+w*w*B*B)))
if __name__=="__main__":
    import time
    for (a,Q,w,l,m) in [("1/2","1/2","1/3","4",0),("7/10","1/2","3/10","4",2),("7/10","1/2","1/10","-5",2),("4/5","1/2","1/2","4",-1),("4/5","1/2","3/4","6",3)]:
        t=time.time(); r=ident(q(a),q(Q),q(w),q(l),m); print(a,Q,w,l,m,{k:(v if isinstance(v,tuple) else v.str(12) if hasattr(v,'str') else v) for k,v in r.items()},round(time.time()-t,2),flush=True)
