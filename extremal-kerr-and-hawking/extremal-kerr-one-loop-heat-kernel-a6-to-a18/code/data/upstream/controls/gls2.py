if not __debug__: raise SystemExit("Disable optimized Python before verification")
# gls2.py : generated from rows/gls.py by replacing the imposed a6 law with an arbitrary fixed list law=[(power,coefficient)] and starting the free heavy terms at power p0
# gls.py : joint generalised least squares.  unknowns: E(mu_i) for s_i<sa (free), b_k of the heavy law, tail coefficients a_pk with Gaussian prior sd A rho^(p-2); (sigma,A,rho) maximise the evidence
import numpy as np,sys,os,json; from an import *; from scipy.optimize import minimize
def load(kind):
    if os.path.exists('rows_%s.npz'%kind): d=np.load('rows_%s.npz'%kind); return d['nu'],d['A'],d['S']
    if kind=='p': return photload()
    ms=list(range(41)) if kind=='s' else [k+.5 for k in range(40)]; p='S_%d.npz' if kind=='s' else 'D_%g.npz'
    A,S=loadrows(p,ms,tail='U_'+p); 
    if os.path.exists('X_'+p%ms[-1]): B,Sx=loadrows('X_'+p,ms,tail='U_'+p); print(kind,'massless column, two runs, max row difference %.1e'%np.abs(np.diff(A[:,0]-B[:,0],axis=0)).max()); A=np.hstack([A,B[:,1:]]); S=np.r_[S,Sx[1:]]
    return np.array(ms)+.5,A,S
def photload(L=22):
    ms=range(L+1); MA=np.array([0,.3,.7,.8,1.2,1.3,1.7,1.8,2.2,2.3,2.7,2.8,3.2,3.3,3.8,4.2,4.7,5.2,5.7,6.2]); S=MA**2; A=np.zeros((L+1,20)); dm=0
    for m in ms:
        t=np.load('PT_%d.npz'%m); Xb=float(t['Xb']); X=float(t['X']); f=(.5 if m==0 else 1)/np.pi; V=np.zeros((L-m+2,20)); U=np.zeros((L-m+1,20))
        for fn,ix in ([('PA_%d.npz'%m,range(20))] if os.path.exists('PA_%d.npz'%m) else [('P_%d.npz'%m,range(14)),('PX_%d.npz'%m,[0]+list(range(14,20)))]):
            d=np.load(fn); assert np.allclose(d['MU'],MA[list(ix)]); k=d['xi']<Xb; assert abs(d['W1'][k].sum()-Xb)<1e-6*Xb; v=np.einsum('lnm,n->lm',d['F'][:,k],d['W1'][k])*f; u=np.einsum('lnm,n->lm',d['Fs'][:,k],d['W1'][k])*f
            if m: v=v+d['T2']; u=u+d['T2s']
            if ix[0]==0 and len(ix)==7: dm=max(dm,np.abs(np.diff(v[:,0]-V[:,0])).max())
            V[:,list(ix)]=v; U[:,list(ix)]=u
        W=t['W'].copy(); j=np.nonzero(t['xi']>.42*X)[0]; z=t['xi'][j]/X; P=(5,7,9); Lg=(5,7); B=np.array([z**-float(p) for p in P]+[z**-float(p)*np.log(z) for p in Lg]).T; I=np.array([X/(p-1) for p in P]+[X/(p-1)**2 for p in Lg]); w=z**5; W[j]+=I@np.linalg.pinv(B*w[:,None],rcond=1e-12)*w; q=np.arange(3,t['G'].shape[2])
        V+=np.einsum('lnk,n,mk->lm',t['G'][:,:,q],W,S[:,None]**q)*f; U+=np.einsum('lnk,n,mk->lm',t['Gs'][:,:,q],W,S[:,None]**q)*f
        g=V; g[1:,0]+=U[:,0]; v=2/3*g[1:]+1/3*g[:-1]; v[0]+=2/3*g[0]; A[m:]+=(v-U)[:L+1-m]
    print('photon: massless column, two runs, max diff %.1e'%dm); return np.array(ms)+.5,A,S
def LAW(x,law): return sum(c*x**-float(q) for q,c in law)
def fit(nu,A,S,sel,cl,n1,N,pm,sa,nb,n,sg,c0=0.,cst=0.,hyper=None,a6fac=1.,verbose=False,ex=False,law=None,p0=2):
    TT=terms(pm)+([(p,q,0) for p in range(3,pm+1,2) for q in range(1,p+1,2)] if ex else [])
    s=S[sel]; mu=np.sqrt(s); C=null(s); lm=np.log(np.where(mu>0,mu,1)); R=(A[:,sel]-(cl*nu[:,None]**2+c0)*mu[None])@C.T; k=np.nonzero((nu>n1)&(nu<=N))[0]; e=nu[k[0]]
    x=np.where(s>0,s,1); hv=s>=sa; y0=R[:k[0]].sum(0)+cst*(C@mu)-sg*(C@np.where(hv,LAW(x,law),0)); y=np.r_[y0/1.,R[k].ravel()]
    cols=[C[:,i] for i in np.nonzero(~hv)[0]]+[C@np.where(hv,(4/x)**(b+float(p0)),0) for b in range(nb)]; nl_=int((~hv).sum()); nm=list(s[~hv])+['b%d'%b for b in range(nb)]; z=np.zeros(len(k)*C.shape[0]); X=np.array([np.r_[c,z] for c in cols]).T; T=[];ps=[]
    for p,q,d in TT:
        u=C@mu**q; v=C@(mu**q*lm); nn=nu[k]**-float(p); t=np.r_[-(v*Z(p,e)-u*Z(p,e,1)),(np.outer(nn,v)-np.outer(nn*np.log(nu[k]),u)).ravel()] if d else np.r_[-u*Z(p,e),np.outer(nn,u).ravel()]; T.append(t); ps.append(p)
    T=np.array(T).T; ps=np.array(ps); w=np.r_[np.full(C.shape[0],np.sqrt(k[0]+1.)),np.ones(len(z))]; nx=X.shape[1]; Xw,Tw,yw=X/w[:,None],T/w[:,None],y/w
    def lev(v,want=False):
        sig,Aa,rho,Bh,la=np.exp(v); px=np.r_[np.full(nl_,1e-2),Bh*la**np.arange(nb)]; M=np.hstack([Xw*px,Tw*(Aa*rho**(ps-2.))]); m=M.shape[1]; Q,Rr=np.linalg.qr(np.vstack([M/sig,np.eye(m)])); b=Q.T@np.r_[yw/sig,np.zeros(m)]; r=np.r_[yw/sig,np.zeros(m)]-Q@b; ev=-.5*r@r-np.log(np.abs(np.diag(Rr))).sum()-len(yw)*np.log(sig)
        if not want: return ev
        Ri=np.linalg.inv(Rr); th=Ri@b; cv=Ri@Ri.T; return ev,th[:nx]*px,cv[:nx,:nx]*np.outer(px,px),np.sqrt(np.mean((M@th-yw)**2)),dict(zip(TT,th[nx:]*Aa*rho**(ps-2.)))
    if hyper is None:
        best=None
        for g in ((1e-11,7e-3,1.6,1e-5,1.),(2e-11,2e-3,3.,1e-5,2.)):
            o=minimize(lambda v:-lev(v) if np.all(np.abs(v)<34) and v[2]<3 else 1e9,np.log(g),method='Nelder-Mead',options=dict(maxiter=500,xatol=.03,fatol=.05)); best=o if best is None or o.fun<best.fun else best
        hyper=np.exp(best.x)
    ev,th,cv,rms,tc=lev(np.log(hyper),True); return dict(zip(nm,sg*1e3*th)),dict(zip(nm,1e3*np.sqrt(np.diag(cv)))),ev,hyper,rms,tc
KW=dict(s=dict(cl=-.5,n=1,sg=1.),d=dict(cl=-1.,n=2,sg=-1.),p=dict(cl=-1.,n=2,sg=1.,c0=-1/3,cst=-1/6))
def run(kind,nu,A,S,smax,sa,nb,n1,N=None,pm=10,drop0=False,**k):
    o=np.argsort(S); sel=np.array([i for i in o if S[i]<smax and not (drop0 and S[i]==0)]); w=KW[kind]; return fit(nu,A,S,sel,w['cl'],n1,N or nu[-1],pm,sa,nb,w['n'],w['sg'],w.get('c0',0.),w.get('cst',0.),**k)
