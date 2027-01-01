if not __debug__: raise SystemExit("Disable optimized Python before verification")
# ens.py : Borel-Leroy-Pade ensemble (no real positive pole, |q| not small), tabulates E(s) for all masses used: median, half spread and members -> law_KIND.npz
import sys,numpy as np; from scipy.special import roots_laguerre,gamma
from borel import coefs,C; import mpmath as mp
S={k:np.load('rows_%s.npz'%k)['S'] for k in 'sdp'}; NM=dict(s='scalar',d='weyl',p='photon'); N=len(C['scalar'])
def member(c,L,M,b,s):
    a=[ci/mp.gamma(i+2+b) for i,ci in enumerate(c[1:L+M+2])]  # c6/s is kept exact, the resummed part starts at c8/s^2
    try: p,q=mp.pade(a,L,M)
    except ZeroDivisionError: return None
    if M:
        r=mp.polyroots(q[::-1],maxsteps=300,extraprec=300)
        if any(mp.re(z)>0 and abs(mp.im(z))<.15*mp.re(z) for z in r): return None
    x,w=np.polynomial.legendre.leggauss(400); P=np.array([float(v) for v in p]); Q=np.array([float(v) for v in q]); o=[]
    for v in s: u=.5*(x+1); t=60*u**3/v; W=.5*w*180*u**2/v; o.append(float(c[0])/v+v**b*np.sum(W*np.exp(-v*t)*t**(b+1)*np.polyval(P[::-1],t)/np.polyval(Q[::-1],t)))
    return np.array(o)
if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else N
    for k in 'sdp':
        c=coefs(NM[k]); s=np.unique(S[k][S[k]>1.4]); g=np.r_[s,1.,2.25,4.,9.,25.,100.]; mem=[];lab=[]
        for tot in (n-2,n-1):
            for L in range(0,tot):
                M=tot-1-L
                if not 0<=M-L<=3: continue
                for b in (0,1,2,4):
                    if k=='p': # photon = V - 2S : resum vector trace and scalar separately (the direct photon series has positive poles)
                        cs=coefs('scalar'); ev=member([u+2*v for u,v in zip(c,cs)],L,M,b,g); es=member(cs,L,M,b,g); e=None if ev is None or es is None else ev-2*es
                    else: e=member(c,L,M,b,g)
                    if e is not None: mem.append(e); lab.append((L,M,b))
        mem=np.array(mem); ex=lambda v:sum(float(ci)/v**(i+1) for i,ci in enumerate(c[:6])); assert np.all(np.abs(mem[:,-1]/ex(100.)-1)<2e-4),mem[:,-1]/ex(100.); med=np.median(mem,0); lo,hi=np.percentile(mem,[16,84],axis=0); np.savez('law_%s_%d.npz'%(k,n),s=g,med=med,hs=(hi-lo)/2,mem=mem,lab=np.array(lab))
        print(NM[k],n,'members',len(lab),[tuple(int(z) for z in v) for v in lab]); print('   s     ',' '.join('%10.4g'%v for v in g)); print('   median',' '.join('%10.3e'%v for v in med)); print('   68% hs',' '.join('%10.1e'%v for v in (hi-lo)/2)); print('   min   ',' '.join('%10.3e'%v for v in mem.min(0))); print('   max   ',' '.join('%10.3e'%v for v in mem.max(0)))
