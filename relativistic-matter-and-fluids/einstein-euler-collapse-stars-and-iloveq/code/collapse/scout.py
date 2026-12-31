import numpy as np
from scipy.integrate import solve_ivp
def son(s,c):
    return np.array([(c-s)/(1-c*s),s,2*c*(c-s)*(1+c*s)/(1+c*c)**2/(1-s*s)])
def fd(y,c):
    z,v,w=y
    g=1+c*c
    j=-w*g*v/z/(1-v*v)
    h=w*g*(1+v*v+v/z)/(1-v*v)
    d=z*(1+c*v)+v+c
    return -(1+c*v)*h-(v+c)*z*j-2*c*v+2*c/g*(d*j+v+c),d,1+j-h
def vec(y,c,r=None):
    f,d,l=fd(y,c)
    p=f/d
    if r is None:
        f,d,_=fd(y,-c)
        r=f/d
    z,v,w=y
    return np.array([z*l,(1-v*v)*(p+r)/2,w*(1+c*c)*(p-r)/(2*c)])
def slopes(y,c):
    def eq(r):
        f,d,_=fd(y+1j*1e-20*vec(y,c,r),-c)
        return (f-r*d).imag*1e20
    a,b,u=eq(0),eq(1),eq(-1)
    return sorted(np.roots([(b+u)/2-a,(b-u)/2,a]))
def shoot(s,c,j,end=.08):
    y=son(s,c)
    r=slopes(y,c)[j]
    if not np.isreal(r):return
    dy=vec(y,c,r)
    if fd(y+1e-6*dy,-c)[1]<0:return
    def stop(x,y):return fd(y,-c)[1]+1e-9
    stop.terminal=True
    h=1e-6
    sol=solve_ivp(lambda x,y:vec(y,c)/x,(1-h,end),y-h*dy,rtol=1e-9,atol=1e-11,events=stop)
    if sol.success and sol.t[-1]==end:
        z,v,w=sol.y[:,-1]
        return v/z+2/(3*(1+c*c)), z/end,w/end**2,r
if __name__=='__main__':
    c=np.sqrt(1/3)
    for s in np.arange(-.65,.42,.02):
        for j in [0,1]:
            a=shoot(s,c,j)
            if a:print(round(s,3),j,*np.round(a,5))
