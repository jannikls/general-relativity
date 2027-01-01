from td import *; import math,glob,sys
from scipy.interpolate import make_interp_spline
xs=lambda e: -(2*(1+e)+2*math.log(e))
Es=[1e-3,1e-6,1e-10,1e-20,1e-40]; wq=abs(.3736716844-.0889623157j)
def load(t):
    r=np.load(t+'.npy'); u,p,s=strain44(r); P=make_interp_spline(u,p,k=5); S=make_interp_spline(u,s,k=5); return u,P,S,r
def win(D,k): return (k*D-8,(k+1)*D-8) if k else (0,D-8)
def meas(t,e,nk=3):
    u,P,S,r=load(t); D=2*xs(e); out=[]
    for k in range(nk):
        lo,hi=win(D,k); hi=min(hi,lo+100 if D>100 else hi,u[-1]); x=np.linspace(max(lo,0),hi,6000); dp=abs(P(x,1)); ds=abs(S(x,1)); dx=x[1]-x[0]
        out.append((dp.max(),ds.max(),np.sqrt((dp**2).sum()*dx),np.sqrt((ds**2).sum()*dx)))
    return out
if __name__=='__main__':
    print('Rhat_k = (|w220|/2) max|h44dot|/max|h22dot|^2 (=|R| for a pure quadratic mode); |R_BH|=0.15348')
    print('eps R | Rhat0 Rhat1 Rhat2 | h22_e1/pr h22_e2/pr | h44_e1/pr h44_e2/pr | L2 ratio e1 e2')
    for e in Es:
        for R in (1.0,.9,.7,.5,.3,.1):
            m=meas('rd_%g_%g'%(e,R),e); q=[wq/2*a[1]/a[0]**2 for a in m]
            print('%g %.1f |'%(e,R),' '.join('%.5f'%z for z in q),'|',' '.join('%.5f'%(m[k][0]/m[0][0]) for k in(1,2)),'|',' '.join('%.5f'%(m[k][1]/m[0][1]) for k in(1,2)),'|',' '.join('%.5f'%(m[k][3]/m[k][2]**2) for k in (0,1,2)))
    print('CONTROL (no f suppression):')
    c=[]
    for e in Es:
        m=meas('cr_%g_1'%e,e); q=[wq/2*a[1]/a[0]**2 for a in m]; c.append((xs(e),q[1],q[2])); print('%g L=%.2f'%(e,xs(e)),' '.join('%.5f'%z for z in q))
    c=np.array(c); print('control slope dRhat1/dL (last two)',(c[-1,1]-c[-2,1])/(c[-1,0]-c[-2,0]),(c[-2,1]-c[-3,1])/(c[-2,0]-c[-3,0]))
    # shape convergence of echo waveforms
    _,P4,S4,_=load('rd_1e-40_1'); D4=2*xs(1e-40)
    for k in (1,2):
        for e in Es[:-1]:
            u,P,S,_=load('rd_%g_1'%e); D=2*xs(e); x=np.linspace(-8,min(D-10,70),3000)
            f=lambda A,B,n:abs(A(x+k*D,n)-B(x+k*D4,n)).max()/abs(B(x+k*D4,n)).max()
            print('echo',k,'eps %g vs 1e-40: rel sup diff h22dot %.2e h44dot %.2e'%(e,f(P,P4,1),f(S,S4,1)))
    # polynomial structure in R (eps=1e-10): h44_e1 = R a + R^2 b
    D=2*xs(1e-10); x=np.linspace(-5+D,D+34,2000); Sd={R:load('rd_1e-10_%g'%R)[2](x,1) for R in (1.,.9,.7,.5,.3,.1)}
    a=(Sd[.5]-.25*Sd[1.])/.25; b=Sd[1.]-a
    for R in (.9,.7,.3,.1): print('R=%.1f  |h44_e1-(R a+R^2 b)|/max = %.1e'%(R,abs(Sd[R]-R*a-R*R*b).max()/abs(Sd[R]).max()))
    Pd=load('rd_1e-10_1')[1](x,1); print('alpha=%.5f beta=%.5f  (Rhat1 pieces: reflected prompt-44, self-interaction at barrier)'%(wq/2*abs(a).max()/abs(Pd).max()**2,wq/2*abs(b).max()/abs(Pd).max()**2))
    for t in ('rd_1e-10_1','rd_1e-10_1_R4m1','rd_1e-10_1_R4i','rd_1e-10_1_R4z','rd_1e-10_m1_R41','rd_1e-10_i_R41'):
        m=meas(t,1e-10); print(t,'Rhat',' '.join('%.5f'%(wq/2*z[1]/z[0]**2) for z in m))
