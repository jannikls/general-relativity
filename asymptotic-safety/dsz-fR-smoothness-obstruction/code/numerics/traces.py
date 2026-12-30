"""Dense samples for the illustration, without interval error bars."""
import dsz_emulate as M
import dszlib as D
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
mp.mp.dps=45
m=mp.mpf
p2=mp.pi**2
u,v=M.run('.0299','-.0364',.001,1e-6,'DOP853',1e-12,True)
def shoot(g,r,d,out):
    y=list(map(float,g.state(m(str(d)),2)))
    z=solve_ivp(M.rhs,(r+d,out),y,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
    assert z.success
    return z.sol
R=m('2.6061525614263624078650229302023042733505635')
G=D.movable_germ(R,m('0.3281835761342976827928022554624137679036326'),N=60)
A=D.a_germ(m('-.152776231109788827129462266866524411226'),m('-.3368360428175999034851770005527387700832'),-.5,N=60)
O=D.origin_germ(m('.025753332809406681180605786')*p2,m('-.032909195260820463239110542')*p2,N=60)
X=shoot(O,0,.01,1.25)
Y=shoot(A,M.A,.01,2.50)
Z=shoot(G,float(R),.01,5.999999)
def state(r):
    if r<.01:return O.state(m(r),2)
    if r<1.25:return X(r)
    if r<=M.A+.01:return A.state(m(r)-D.A_SING_mp(),2)
    if r<2.5:return Y(r)
    if r<=float(R)+.01:return G.state(m(r)-R,2)
    return Z(r)
print('r,match,emulation,T,S')
for r in np.linspace(0,5.999999,301):
    s=[float(a) for a in state(r)]
    print(','.join('%.11g'%x for x in [r,s[0]/M.PI2,(u if r<M.A else v).sol(r)[0]/M.PI2,*M.TS(r,s)]))
