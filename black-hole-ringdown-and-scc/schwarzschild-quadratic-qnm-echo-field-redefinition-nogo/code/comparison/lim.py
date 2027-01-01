from fdr import *
w0=.3736716844180418-.0889623156889357j
at=run(w0,-40.); mu=.5+2*(-2j*w0); mu=.5-4j*w0
xs_=np.linspace(-38,-14,60); a=[];J=[]
for x in xs_: q=at(x); a.append(q[4]);J.append(q[2])
a=np.array(a);J=np.array(J); 
def lim(v,mus):
    G=np.array([np.exp(m*xs_) for m in mus]).T; return np.linalg.lstsq(G,v,rcond=None)[0][0]
for K in (3,4,5):
    # in-in forced tower f^n e^{2 S2 x}; in x in homogeneous 44: f^n e^{2 S2 x}; in-out: f^n e^{S2 x}; out-out f^n
    A=lim(a,[0]+[mu+.5*n for n in range(K)]+[.5+-2j*w0+.5*n for n in range(2)]+[.5]); Jm=lim(J,[0]+[mu+.5*n for n in range(K)]+[.5,1.])
    R=CN*(-A/Jm+smap(-1j*w0,-1j*w0)); print('K',K,'R(w->w220)=%.9f%+.9fi'%(R.real,R.imag),'err %.1e'%abs(R-(0.153122626964-0.010443911003j)))
