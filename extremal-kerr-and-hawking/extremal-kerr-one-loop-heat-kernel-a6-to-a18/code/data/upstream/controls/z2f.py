if not __debug__: raise SystemExit("Disable optimized Python before verification")
# z2.py kind n : kappa with the heavy law completely fixed by the resummed exact series (no free heavy parameter); variations of cut, tail start, mass range, last row, member of the ensemble
import sys,numpy as np; from gls2 import *
EX=dict(s=(1/423360,-13/43200),d=(-1/211680,-1297/1209600),p=(1/211680,-1307/302400))
kind=sys.argv[1]; n=int(sys.argv[2]); nu,A,S=load(kind); L=np.load('law_%s_%d.npz'%(kind,n)); w=KW[kind]
c6,c8=[v/np.pi for v in EX[kind]]
import gls2; LAW0=gls2.LAW; N0,n1s=dict(s=(33.5,(14,18)),d=(36.5,(14,18)),p=(20.5,(6,8)))[kind]
def setup(kind,n): return nu,A,S,L,w,N0,n1s
def go(tab,smax,sa,n1,N,ex=True,drop0=False,hyper=None):
    gls2.LAW=lambda x,law:np.array([0. if v<sa else tab[np.argmin(abs(L['s']-v))] for v in x])
    o=np.argsort(S); sel=np.array([i for i in o if S[i]<smax and not(drop0 and S[i]==0)]); r=fit(nu,A,S,sel,w['cl'],n1,N,10,sa,0,w['n'],w['sg'],w.get('c0',0.),w.get('cst',0.),ex=ex,law=[],hyper=hyper); gls2.LAW=LAW0; return r
