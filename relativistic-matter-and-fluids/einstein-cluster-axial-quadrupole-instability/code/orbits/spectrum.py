"""Numerical Galerkin response in the open right half-plane. No interval claims."""
import settings, evolution as ev
import numpy as np
from scipy.interpolate import CubicSpline,BSpline
from scipy.sparse import diags, bmat, csr_matrix
from scipy.sparse.linalg import splu
from scipy.optimize import brentq
from scipy.special import roots_legendre
from background import star
import sys
class Model:
    carrier=5
    def __init__(self,width,level,N,centres,energies,j,angles):
        ev.width2=width**2
        r,m,mu,d,P,w,err,it=star(width,level)
        self.mu=CubicSpline(r,mu)
        self.ell=CubicSpline(r,r*r*w/(1-w))
        self.mass=CubicSpline(r,m)
        self.M=m[-1]
        self.N=N
        self.knots=np.r_[np.linspace(.1,6.1,6*N+1),6.1*1.1**np.arange(1,85)]
        self.A,self.K,self.R,self.B,self.T=self.field()
        G,H,self.nu,self.D,self.F,_=ev.orbits(self,self,energies,centres,j,angles,3)
        self.G,self.H=G.tocsr(),H.tocsr()
        print('model',width,level,N,centres,energies,j,angles,'orbits',len(self.nu)//(2*j+1),'mass',self.M,'residual',err,flush=True)
    def metric(self,r):
        x=np.clip(r,.1,8)
        k=np.sqrt(1-2*self.mass(x)/r)
        return k,np.where(r>8,k,np.exp(self.mu(x)))
    def basis(self,r,derivative=False):
        a,b=self.knots[0],self.knots[-1]
        knots=np.r_[np.full(4,a),self.knots,np.full(4,b)]
        u=csr_matrix(BSpline.design_matrix(r,knots,4))[:,1:-1]
        v=csr_matrix(BSpline.design_matrix(r,knots[1:-1],3))
        if not derivative:return u,v
        n=v.shape[1]
        grad=v@diags(4/(knots[5:-1]-knots[1:-5]))@diags([-1.,1.],[-1,0],shape=(n,n-1))
        return u,v,grad
    def field(self):
        z,w=roots_legendre(10)
        dr=np.diff(self.knots)[:,None]/2
        r=(self.knots[:-1,None]+dr*(1+z)).ravel()
        k,a=self.metric(r)
        u,v,g=self.basis(r,True)
        g=diags(k*a)@g
        dy=(dr*w).ravel()/(k*a)
        q=diags(dy*r**4/a**2)
        t=diags(dy*4*r*r)
        return (u.T@t@u+g.T@q@g,g.T@q@v,v.T@q@v,v.T@t@v,u.shape[1])
    def matrix(self,l,coupling=1.,control='all'):
        F=self.F
        if control=='energy':F=self.nu*self.D
        nu=self.nu
        p=coupling*F/(l*l+nu*nu)
        G,H=self.G,self.H
        if control=='time': H=H*0
        q=p*nu
        U=self.A-G.T@diags(q)@G
        V=self.B+l*l*self.R+H.T@diags(q-coupling*self.D)@H
        Z=l*(G.T@diags(p)@H-self.K)
        return bmat([[U,Z],[Z.T,V]],format='csc')
    def determinant(self,l,**kw):
        M=self.matrix(l,**kw)
        # Interlace fields, in radial order. Account for all permutations.
        order=np.argsort(np.r_[np.arange(self.T)+.5,np.arange(M.shape[0]-self.T)])
        lu=splu(M[order,:][:,order],permc_spec='NATURAL')
        d=lu.U.diagonal()
        assert np.isfinite(d).all() and np.min(abs(d))>0
        p=lu.perm_r.copy()
        sign=1
        for i in range(len(p)):
            while p[i]!=i:
                k=p[i];p[i],p[k]=p[k],p[i];sign=-sign
        assert np.array_equal(lu.perm_c,np.arange(len(p)))
        return sign*np.prod(d/abs(d)),np.log(abs(d)).sum()
    def root(self,a,b,**kw):
        shift=self.determinant(a,**kw)[1]
        def fun(l):
            sign,y=self.determinant(l,**kw)
            return sign*np.exp(np.clip(y-shift,-500,500))
        return brentq(fun,a,b,xtol=2e-12)
def scan(m,edges):
    signs=[int(m.determinant(x)[0]) for x in edges]
    print('signs',signs,flush=True)
    for i,(a,b) in enumerate(zip(edges,edges[1:])):
        if signs[i]!=signs[i+1]: print('root',m.root(a,b),flush=True)
if __name__=='__main__':
    args=list(map(int,sys.argv[1:]))
    w=args[0]
    m=Model(w/1000,*args[1:])
    scan(m,np.array({10:[400,1100,1650,2200,2750,3200],30:[1200,2400],3:[3250,3400]}[w])*1.e-6)
