from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
import numpy as np
def star(d,c):
    def f(x,Y):
        u,v=Y
        z=c*(1-x)
        a=4*np.pi*z**(2*d-1)
        g=(3*d-1)*c*z**(d-1)*(1-2*v)/(1+z**d)/(v+a*z**d*u)
        return 2*u*g,(a*u-v)*g
    U=2*(3*d-1)*c**d/(1+c**d)/(4*np.pi*c**(2*d-1)*(1/3+c**d))
    V=4*np.pi*c**(2*d-1)*U/3
    x=1e-8
    u,v=solve_ivp(f,(x,1),[x*U,x*V],rtol=3e-13,atol=1e-15,method='DOP853').y[:,-1]
    return v*np.sqrt(u),np.sqrt(u)
if __name__=='__main__':
    for d in [1,2]:
        c=minimize_scalar(lambda c:-star(d,c)[0],bounds=(.05,1),method='bounded',options={'xatol':1e-10}).x
        print(d,c,star(d,c))
