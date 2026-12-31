"""Normalized diagonal likelihood and a shared gap error sensitivity test."""
from model import *
from scipy.optimize import minimize, brentq
import csv
def fit_lik(C,shared):
    def objective(p):
        mean,sd=predict(C,p)
        if shared:
            # First-order common run-position error. Keep signed slopes.
            z,e,g=p[:3]
            slope=np.einsum('ij,j->i',(C[:,:,0]+e*(C[:,:,1]+e*C[:,:,2]))[:,1:],np.arange(1,6)*z**np.arange(5))/1.4
            a,b,d,l=rad
            u=(S+3.9+1.4*z)*.001
            fac=(1+.005*g)*(a+(1-a)*np.cos((b+d*np.exp(l*u))*.035*p[3:][epochs]))
            v=(slope*fac*DS/err).reshape(3,95)
            t=((mean-obs)/err).reshape(3,95)
            den=1+(v*v).sum(axis=0)
            q=(t*t).sum()-(np.sum(v*t,axis=0)**2/den).sum()+np.log(den).sum()
        else:
            q=np.sum(((mean-obs)/sd)**2+2*np.log(sd/err))
        return q+np.sum(p*p)
    def jac(x):
        return np.array([objective(x+1e-20j*v).imag/1e-20 for v in np.eye(7)])
    r=minimize(objective,fit(C)[1],jac=jac,method='BFGS',options={'gtol':1.e-7})
    assert np.linalg.norm(r.jac)<1.e-4
    return r.fun,r.x
if __name__=='__main__':
    bal=Balance()
    with open('results/likelihood.csv','w') as f:
        out=csv.writer(f,lineterminator='\n');out.writerow(['covariance','kernel','R_um','minus2logL','delta','z','eps','g','r1','r2','r3','r4'])
        for name in 'GEY':
            for shared in (False,True):
                base=fit_lik(bal.base,shared)[0]
                def contrast(r):
                    val,p=fit_lik(bal.coeff(name,r),shared)
                    out.writerow(['shared' if shared else 'diagonal',name,r,val,val-base,*p])
                    return val-base
                grid=[contrast(r) for r in (0,10,14,18,22,26,30,32,34,36,37,38,40,42)]
                assert min(grid)>-1.e-7
                print(name,'shared',shared,'base',base,'2.70554,3.84,3.84146',
                      [brentq(lambda r:contrast(r)-q,27,42,xtol=1.e-6) for q in (2.705543454,3.84,3.841458821)],flush=True)
