if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
from math import *
from scipy.optimize import minimize_scalar
for n in [2,3,4]:
 k=(n+2)//2; e=n+2-2*k
 print(n)
 for t in [.0001,.01,.1,.3,.5,.75,.9,.99,.99999]:
    A=(1-t**(n+2))/(1-t**n)
    def rn(u):
        return (1-(1+t**(n+1))*u**((n+1)/2))/((n+1)*sqrt((t*u)**n*(1-A*u)))
    def mp(u):
        y=sqrt(u);x=t*y
        w=(t**(2-e)*(1-u)/(1-t*t*u))**(1/k)
        a2=u*(w-t*t)/(1-w)
        if a2<0:return 100
        h=(1-u)*y**(e-2)*((u+a2)/(1+a2))**k
        r2=(2-e)/n*a2/(1+a2)**2
        me=(h**n*r2**((e-2)/2)*(r2+a2/(1+a2)**2)**k)**(1/(n+1))
        if (e-2)+2*k*x*x/(x*x+a2)-2*x*x/(1-x*x)<0:return 100
        return (1-h*(y/(1-u)+x/(1-x*x)))*2/((n+1)*me)
    for f in [rn,mp]:
        b=1/A
        d=minimize_scalar(f,bounds=(b*.0001,b*(1-1.e-12)),method='bounded',options={'xatol':1.e-14})
        print(t,f.__name__,round(d.x,8),round(d.fun,9),end='   ')
    print()
