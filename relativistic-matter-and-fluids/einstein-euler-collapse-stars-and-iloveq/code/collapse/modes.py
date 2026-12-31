"""Nonvalidated DOP853 check with first-order endpoint starts."""
from scout import np,solve_ivp,vec,son,slopes
from scipy.optimize import root,brentq
import css as C
from flint import acb
def det(L,eps=1e-6):
    L=complex(L)
    k=C.k
    s=C.B('.11243940138809833622376302760313511665531443293515')
    y0,Y=C.sonic(s,acb(L))
    init=[complex(v)+eps*complex(d) for v,d in zip(y0,Y)]
    C.k,C.c,C.g=1/3,np.sqrt(1/3),4/3
    try:
        z,u=.8086689563184428,5.820980131635416
        def run(x,y):
            sol=solve_ivp(lambda t,a:np.array(C.rhs(t,a,L))/t,(x,.625),y,method='DOP853',rtol=2e-11,atol=2e-13)
            assert sol.success
            return sol.y[:,-1]
        p=run(eps,C.centre(z,u,L,0,1))
        q=run(1-eps,init)
        a,b,d=C.rhs(.625,p[:3],None)
        G=[a+(1-L)*p[0],b+p[1],d+2*p[2]]
        return np.linalg.det([p[3:],q[3:],G])
    finally:C.k,C.c,C.g=k,k.sqrt(),1+k
def damped(l,eps):
    def f(x):
        y=det(complex(*x),eps)
        return y.real,y.imag
    ans=root(f,[l.real,l.imag],tol=2e-8)
    return complex(*ans.x),np.linalg.norm(ans.fun)
if __name__=='__main__':
    for l in [2.81,-.4+3.6j,-.8+6j,-.4+2j]:
        print(l,damped(l,1e-5),flush=True)
