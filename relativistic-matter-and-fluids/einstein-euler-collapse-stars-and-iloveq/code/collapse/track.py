"""Diagnostic continuation in k. Evolve the mass perturbation independently."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root_scalar
from scout import vec,son,slopes
def determinant(row,L,eps=2e-6):
    k,z0,u0,s=row
    c=np.sqrt(k)
    g=1+k
    def coeff(y):
        Z,v,w,dZ,dv,dw,da=y
        e=1-v*v
        J=-g*w*v/(Z*e)
        A=1+2*w*(1+k*v*v)/e-2*J
        H=(A-1)/2+w*(k+v*v)/e
        dJ=-g*((dw*v+w*dv)/Z-w*v*dZ/Z**2+2*w*v*v*dv/(Z*e))/e
        dH=A*da+dw*(k+v*v)/e+2*w*v*g*dv/e**2
        dL=-A*da+dw*(1+k*v*v)/e+2*w*v*g*dv/e**2
        def acoustic(a):
            d=Z*(1+a*v)+v+a
            dd=dZ*(1+a*v)+dv*(1+a*Z)
            f=-(1+a*v)*H-(v+a)*Z*J-2*a*v+2*a/g*(d*J+v+a)
            df=-(1+a*v)*dH-a*dv*H-dv*Z*J-(v+a)*(dZ*J+Z*dJ)-2*a*dv+2*a/g*(dd*J+d*dL+dv)-L*Z*(1+a*v)*(dv/e+a/g*(dw/w-2*da))
            return d,dd,f,df
        return J,H,dJ,dH,dL,acoustic(c),acoustic(-c)
    def rhs(x,y):
        Z,v,w,dZ,dv,dw,da=y
        J,H,dJ,dH,dL,p,m=coeff(y)
        def char(d,dd,f,df):return f/d,(df-dd*f/d)/d
        p,dp=char(*p)
        m,dm=char(*m)
        return np.array([Z*(1+J-H),(1-v*v)*(p+m)/2,w*g*(p-m)/(2*c),
                         dZ*(1+J-H)+Z*(dL-dH),(1-v*v)*(dp+dm)/2-v*dv*(p+m),
                         g*(dw*(p-m)+w*(dp-dm))/(2*c),dL])/x
    a=son(s,c)
    dy=vec(a,c,slopes(a,c)[1])
    dZ=(k-1)/(1-c*s)**2
    def conditions(dw,da):
        _,_,j,_,l,_,m=coeff([*a,dZ,1,dw,da])
        return np.array([j-l-L*da,m[-1]])
    f=conditions(0,0)
    dw,da=np.linalg.solve(np.stack([conditions(1,0)-f,conditions(0,1)-f],axis=1),-f)
    def run(x,y):
        out=solve_ivp(rhs,(x,.625),y,method='DOP853',rtol=3e-9,atol=2e-12)
        assert out.success
        return out.y[:,-1]
    q=run(1-eps,[*(a-eps*dy),dZ,1,dw,da])
    p=run(eps,[eps*z0,-2*eps*z0/(3*g),eps**2*u0,0,-eps*L*z0/(3*g),eps**2*u0,eps**2*u0/3])
    dz,dv,_=vec(p[:3],c)
    J=coeff(p)[0]
    return np.linalg.det([p[[3,4,6]],q[[3,4,6]],[dz-L*p[0],dv,J]])
def track(rows):
    x=rows[:,0]
    n=int(np.argmin(abs(x-1/3)))
    vals=np.zeros_like(x)
    for indices in [range(n,-1,-1), range(n,len(x))]:
        l=2.81055
        slope=-6
        k=1/3
        for i in indices:
            if vals[i]:continue
            guess=l+slope*(x[i]-k)
            sol=root_scalar(lambda a:determinant(rows[i],a),method='secant',x0=guess,x1=guess+.0001,xtol=1e-8)
            assert sol.converged and abs(sol.root-guess)<.3,(i,x[i],guess,sol.root)
            vals[i]=sol.root
            if x[i]!=k:slope=(sol.root-l)/(x[i]-k)
            k,l=x[i],sol.root
            print(i,k,l,1/l,flush=True)
    return vals
if __name__=='__main__':
    a=np.loadtxt('branch.csv',delimiter=',')
    v=track(a)
    np.savetxt('growing.csv',np.c_[a[:,0],v,1/v],header='k,lambda,reciprocal',delimiter=',')
    from diagnostics import plot
    assert np.all(np.diff(v)<0) and np.all(v>1)
    plot('exponent.svg','One spherical growing mode along the sampled branch','Equation of state κ','Reciprocal of λ',[('1 / λ',a[:,0],1/v)])
