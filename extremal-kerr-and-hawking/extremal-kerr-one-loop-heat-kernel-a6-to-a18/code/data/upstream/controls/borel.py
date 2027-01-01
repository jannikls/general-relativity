if not __debug__: raise SystemExit("Disable optimized Python before verification")
# borel.py : Pade-Borel resummation of the exact large-mass series. E(s)=int_0^inf dt e^{-st} B(t), B(t)=sum c_n t^(n-3)/(n-3)!
import json,sys,numpy as np
from mpmath import mp,mpf,pade,polyval,polyroots,quad,inf,exp,pi
mp.dps=40
C=json.load(open('coef.json')); fr=lambda s:mpf(s.split('/')[0])/mpf(s.split('/')[1] if '/' in s else 1)
def coefs(k): return [fr(u)/pi+fr(w) for q,u,w,c in C[k]]
def padeE(k,L,M,nmax=None):
    b=[c/mp.factorial(i) for i,c in enumerate(coefs(k)[:L+M+1])]; p,q=pade(b,L,M); r=polyroots(q[::-1],maxsteps=200,extraprec=200) if M else []
    return p,q,[z for z in r if abs(mp.im(z))<1e-20 and mp.re(z)>0]
def E(pq,s): p,q=pq; return quad(lambda t:exp(-s*t)*polyval(p[::-1],t)/polyval(q[::-1],t),[0,mpf(1)/s,4/mpf(s),12/mpf(s),40/mpf(s),120/mpf(s)])
if __name__=='__main__':
    S=[1,2.25,4,6.25,9,16,25,45,100,400]; N=len(C['scalar'])
    for k in C:
        print(k,'  s ='+''.join('%12g'%s for s in S)); c=coefs(k)
        for L,M in [(L,n-1-L) for n in (N-1,N) for L in range(0,n) if 0<=n-1-L<=L+2 and L<=n-1-L+1]:
            p,q,bad=padeE(k,L,M); print('[%d/%d]'%(L,M),'POLE' if bad else '    ',''.join('%12.3e'%float(E((p,q),s)) for s in S) if not bad else [mp.nstr(z,3) for z in bad])
        for n in (2,3,4): print('sum%d     '%n,''.join('%12.3e'%float(sum(c[i]/mpf(s)**(i+1) for i in range(n))) for s in S))
