"""Exploratory spherical family. No interval claims."""
from scout import *
from scipy.optimize import root
def fit(k,Y):
    c=np.sqrt(k)
    eps=2e-6
    def fun(p):
        z,u,s=p
        a=son(s,c)
        r=slopes(a,c)[1]
        if not np.isreal(r):return [100,100,100]
        def side(t,y):
            f=solve_ivp(lambda x,v:vec(v,c)/x,(t,.625),y,method='DOP853',rtol=3e-10,atol=2e-13)
            return f.y[:,-1]
        b=side(1-eps,a-eps*vec(a,c,r))
        d=side(eps,[eps*z,-2*eps*z/(3*(1+k)),eps**2*u])
        return (b-d)/np.array([c,c,k])
    p=root(fun,Y,tol=2e-9)
    assert np.linalg.norm(p.fun)<1e-6,(k,p.fun)
    return p.x
def scan():
    k=1/3
    Y=np.array([.8086689563,5.820980132,.1124394014])
    rows=[[k,*Y]]
    for grid in [np.linspace(k,.85,40)[1:],np.r_[np.linspace(k,.04,24)[1:],np.geomspace(.04,.005,15)[1:]]]:
        ks=k
        p=Y
        dy=0
        for a in grid:
            q=fit(a,p+dy*(a-ks))
            dy=(q-p)/(a-ks)
            ks,p=a,q
            rows.append([a,*p])
    return np.array(sorted(rows))
if __name__=='__main__':
    a=scan()
    print(a[::6])
    np.savetxt('branch.csv',a,delimiter=',',header='k,z,u,s')
