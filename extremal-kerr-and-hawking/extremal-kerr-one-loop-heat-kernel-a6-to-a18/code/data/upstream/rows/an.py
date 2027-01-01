if not __debug__: raise SystemExit("Disable optimized Python before verification")
# an.py : direct single-mass analysis.  B(mu)=sum of all rows is known modulo {1,s,s^2} (s=mu^2).  tail: nu^-p mu^k [ln]; a0-log V s^2 ln s; large-s law n a6/s + b/s^2 + ...
import numpy as np,sys,os,glob; from conv import tailw
a6=1/(423360*np.pi); V0=-1/(24*np.pi)
def Z(p,x,d=0,K=40):
    """Hurwitz zeta (d=0) or sum ln(n+x)(n+x)^-p (d=1), p>1, Euler-Maclaurin from x+K"""
    n=np.arange(K)+x; y=x+K; f=n**-float(p)*(np.log(n) if d else 1); B=(1/12,-1/720,1/30240,-1/1209600)
    L=np.log(y) if d else 1.; I=y**(1.-p)*(L/(p-1)+(1/(p-1)**2 if d else 0)); t=f.sum()+I+.5*y**-float(p)*L
    A,Bc=(1.,0.) if d else (0.,1.)      # derivative of (A ln y + Bc) y^-q : -> (-qA ln y + A - q Bc) y^-(q+1)
    q=float(p)
    for j in range(1,8):
        A,Bc,q=-q*A,A-q*Bc,q+1
        if j%2: t-=B[(j-1)//2]*(A*np.log(y)+Bc)*y**-q
    return t
def null(S): L=np.log(np.where(S>0,S,1)); M=np.array([S**0,S,S*S,S*L,S*S*L]); return np.linalg.svd(M/np.abs(M).max(1,keepdims=True))[2][5:]
def loadrows(pat,ms,lo=.42,tail=None):
    """rows summed over m.  tail pattern given: xi>Xb is taken from the polynomial-in-s data (k>=3 only)"""
    A=None; N=len(ms)
    for i,m in enumerate(ms):
        d=np.load(pat%m); f=.5 if m==0 else 1; S=d['MU']**2
        if tail is None: v=np.einsum('lnm,n->lm',d['F'],tailw(d['xi'],d['W1'],lo))/np.pi*f+d['T2']
        else:
            t=np.load(tail%m); k=d['xi']<t['xi'][0]*.9999; nk=int(k.sum()); nk-=nk%4; Xb=float(t['X'])/7; k=d['xi']<Xb; assert abs(d['W1'][k].sum()-Xb)<1e-6*Xb
            v=np.einsum('lnm,n->lm',d['F'][:,k],d['W1'][k]); W=t['W'].copy(); X=float(t['X']); j=np.nonzero(t['xi']>lo*X)[0]; z=t['xi'][j]/X; P=(5,7,9,11); Lg=(5,7); B=np.array([z**-float(p) for p in P]+[z**-float(p)*np.log(z) for p in Lg]).T; I=np.array([X/(p-1) for p in P]+[X/(p-1)**2 for p in Lg]); w=z**5; W[j]+=I@np.linalg.pinv(B*w[:,None],rcond=1e-12)*w
            q=np.arange(3,t['G'].shape[2]); v=v+np.einsum('lnk,n,mk->lm',t['G'][:,:,q],W,S[:,None]**q); v=v/np.pi*f+d['T2']
        if A is None: A=np.zeros((N,v.shape[1]))
        A[i:]+=v[:N-i]
    return A,S
def terms(pm,kmin=1):
    T=[]
    for p in range(2,pm+1):
        if p%2==0: T+=[(p,k,0) for k in range(kmin,p+4,2)]
        else: T+=[(p,k,d) for k in range(6,p+4,2) for d in (1,0)]
    return T
def total(nu,A,S,cl,n1,N,pm,sel=None,ridge=0.,c0=0.,cst=0.):
    """returns vector E in the null space (C@E) , C, rms, tail coefficients.  cl nu^2 mu = classical row"""
    sel=np.arange(len(S)) if sel is None else sel; s=S[sel]; mu=np.sqrt(s); C=null(s); lm=np.log(np.where(mu>0,mu,1)); k=(nu>n1)&(nu<=N); R=(A[:,sel]-(cl*nu[:,None]**2+c0)*mu[None])@C.T; T=terms(pm); M=[]
    for p,q,d in T:
        u=C@mu**q; M.append((np.outer(nu[k]**-float(p),C@(mu**q*lm))-np.outer(nu[k]**-float(p)*np.log(nu[k]),u)).ravel() if d else np.outer(nu[k]**-float(p),u).ravel())
    M=np.array(M).T; sc=np.linalg.norm(M,axis=0); y=R[k].ravel()
    if ridge: q=np.linalg.solve((M/sc).T@(M/sc)+ridge*np.eye(M.shape[1]),(M/sc).T@y)/sc
    else: q=np.linalg.lstsq(M/sc,y,rcond=1e-13)[0]/sc
    rms=np.sqrt(np.mean((M@q-y)**2)); e=nu[nu<=N][-1]+1; t=0
    for (p,z,d),c in zip(T,q): t=t+c*((C@(mu**z*lm))*Z(p,e)-(C@mu**z)*Z(p,e,1) if d else (C@mu**z)*Z(p,e))
    return R[nu<=N].sum(0)+t+cst*(C@mu),C,rms,dict(zip(T,q))
def extract(Ec,C,s,n,sa,nb=2,freeA6=False,sgn=1.):
    """solve for E(mu_i), masses below sa.  E(s>=sa)=sgn*n*a6/s+sum b_k/s^(k+2).  returns dict, residual, condition-type amplification for the lightest mass"""
    x=np.where(s>0,s,1); hv=s>=sa; y=Ec.copy(); cols=[]; nm=[]
    if freeA6: cols.append(C@np.where(hv,1/x,0)); nm.append('a6')
    else: y=y-sgn*n*a6*(C@np.where(hv,1/x,0))
    for b in range(nb): cols.append(C@np.where(hv,x**-(b+2.),0)); nm.append('b%d'%b)
    for i in np.nonzero(~hv)[0]: cols.append(C[:,i]); nm.append(s[i])
    M=np.array(cols).T; sc=np.linalg.norm(M,axis=0); P=np.linalg.pinv(M/sc,rcond=1e-14)/sc[:,None]; q=P@y; return dict(zip(nm,q)),np.linalg.norm(M@q-y)/np.sqrt(max(1,len(y)-len(q))),dict(zip(nm,np.linalg.norm(P,axis=1)))
if __name__=='__main__':
    kind=sys.argv[1]; n=1 if kind=='s' else 2; sg=1. if kind=='s' else -1.
    pat,ms=('S_%d.npz',list(range(41))) if kind=='s' else ('D_%g.npz',[k+.5 for k in range(40)]); cl=-.5 if kind=='s' else -1.
    ms=ms[:next((i for i,m in enumerate(ms) if not os.path.exists(pat%m)),len(ms))]; A,S=loadrows(pat,ms,tail=(('U_'+pat) if os.path.exists('U_'+pat%ms[0]) else None)); nu=np.array(ms)+.5; print(kind,'rows',len(ms),flush=True); Nm=nu[-1]
    for N in (Nm,np.floor(.75*Nm)+.5*(kind=='s')):
        for pm in (6,7,8,9,10):
            for f in (.2,.3,.4):
                E,C,r,t=total(nu,A,S,cl,f*N,N,pm); o=[]
                for sa in (2.5,4.,5.):
                    for nb in (1,2): d,res,am=extract(E,C,S,n,sa,nb,sgn=sg); o.append('%+.5f'%(sg*1e3*d[0.]))
                print('N=%.0f pm=%d n1=%.0f rms %.0e kappa*1e3 (sa=2.5,4,5; nb=1,2)'%(N,pm,f*N,r),*o,'res %.0e amp %.0f'%(res,am[0.]),flush=True)
