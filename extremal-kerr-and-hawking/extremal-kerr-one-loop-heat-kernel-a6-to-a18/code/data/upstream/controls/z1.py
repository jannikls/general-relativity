if not __debug__: raise SystemExit("Disable optimized Python before verification")
# z1.py kind : kappa with (A) the original law, (B) corrected a6, (C) exact a6+a8, over a grid of cuts
import sys; from gls2 import *
pi=np.pi; EX=dict(s=(1/423360/pi,-13/43200/pi),d=(-1/211680/pi,-1297/1209600/pi),p=(1/211680/pi,-1307/302400/pi))
kind=sys.argv[1]; nu,A,S=load(kind); G=dict(s=(33.5,(14,18)),d=(36.5,(14,18)),p=(20.5,(6,8)))[kind]; c6,c8=EX[kind]; old=abs(c6)
for lab,law,p0 in (('A old',[(1,old)],2),('B a6 ',[(1,c6)],2),('C a68',[(1,c6),(2,c8)],3)):
    for smax in (45.,28.):
        for sa in (4.,6.):
            for nb in (3,5):
                if smax<30 and sa>5: continue
                for n1 in G[1]:
                    t,sd,ev,hy,rms,tc=run(kind,nu,A,S,smax,sa,nb-(p0-2),n1,N=G[0],ex=True,law=law,p0=p0)
                    K=[k for k in t if not isinstance(k,str)]; near=lambda v:min(K,key=lambda k:abs(k-v))
                    print(kind,lab,'smax %g sa %g nb %d n1 %d kappa %+.5f(%.5f) ev %.1f sig %.1e |'%(smax,sa,nb,n1,t[0.],sd[0.],ev,hy[0]),' '.join('%.2f:%+.5f(%.5f)'%(k,t[k],sd[k]) for k in map(near,(.5,1.5,2.9))),' '.join('p%d:%+.2e(%.0e)'%(p0+i,t['b%d'%i],sd['b%d'%i]) for i in range(nb-(p0-2))),flush=True)
