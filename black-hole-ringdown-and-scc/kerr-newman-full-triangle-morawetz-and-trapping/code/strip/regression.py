"""Heuristic checks, independent of all interval acceptance tests."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import numpy as np
from scipy.special import eval_jacobi,roots_legendre
from scipy.integrate import solve_ivp
import sympy as sp
rng=np.random.default_rng(161803)
v,wt=roots_legendre(120)
s=np.sqrt(1-v*v)
def basis(n,b):
    mat=np.array([eval_jacobi(j,b,b,v) for j in range(n)])
    return mat/np.sqrt((mat**2@(wt*s**(2*b)))[:,None])
P=basis(37,1);R=basis(36,2)
X=(P*(v*wt*s**2))@P.T
Y=(R*(v*wt*s**4))@R.T
Z=(P*(wt*s**4))@R.T
off=np.vstack([np.zeros((1,36)),np.diag(-np.sqrt(np.arange(1,37)*np.arange(4,40)))])
def spectrum(q,z,X=X,Y=Y,Z=Z):
    Q=np.sqrt(q);b=2*Q/(1-q);C=1.5/Q
    S=off+z*(1+q)/(1-q)*Z
    E=np.block([[-C*np.eye(37)-z*b*X,S],[S.T,C*np.eye(36)+z*b*Y]])
    return np.linalg.eigvalsh(E)
margins=[]
for j in range(400):
    q=rng.uniform(.005,.99); z=rng.uniform(-1,1)*np.sqrt(1-q)*rng.uniform(-2,2)
    C=1.5/np.sqrt(q); b=2*np.sqrt(q)/(1-q)
    L=spectrum(q,z)
    margins.append([L[36]**2-C*C,L[37]**2-C*C-4,
       min((L+C)*(L-np.sqrt(C*C+4))-(z*b)**2)])
print('400 truncations min negative E, positive E-4, moving residual',np.min(margins,axis=0))
assert np.min(margins)>-1.e-9
def rel(a,b):return abs(a-b)/max(1.,abs(a),abs(b))
errs=[]
for _ in range(10):
    Q=rng.uniform(.1,.98);q=Q**2;z=rng.uniform(-2,2)
    C=1.5/Q; b=2*Q/(1-q); t=b*Q;d=np.sqrt(C*C+4)-C
    p,r=[np.polynomial.Polynomial(rng.normal(size=7)) for j in (0,1)]
    a=s**1.5*p(v); h=s**2.5*r(v); a1=-s**2.5*p.deriv()(v);h1=-s**3.5*r.deriv()(v)
    ap=-C*a-h1-4*v/s*h+z*((1+t)*s*h-b*v*a)
    hp=C*h+a1+z*((1+t)*s*a+b*v*h)
    raw=ap**2+hp**2-d*(ap*a+hp*h)-(C*(C+d)+z*z*b*b)*(a*a+h*h)
    y=a1-d*h; e=d*b-t
    density=y*y-(2+e)*z*s*y*a/2+(z*s*a)**2+h1*h1-(4-e)*z*s*h1*h/3+(z*s*h)**2
    errs.append(rel(wt@(raw/s),wt@(density/s)))
print('10 integrated forms maximum relative discrepancy',max(errs))
assert max(errs)<1.e-10
x,q,k,X,w,L,eta,c=sp.symbols('x q k X w L eta c')
D=1-q; a2=D-k;y=x+2;T=D*x+2
F=k*x*x+(2+2*D+2*k)*x+8+4*D+4*eta*q*a2/D**2+8/x
H=x*y/F;g=sp.log(x*y*F).diff(x)/4
p=(2*D**2*x**3+7*D*x*x+(3-D)**2*x-4*D)/(y*T**2)
E=L**2-9/(4*q)-(1-eta)*w**2*4*q*a2/D**2
V=(p+E-2*sp.sqrt(q)*L/T)/F+H*(g.diff(x)+g**2)+H.diff(x)*g/2
Z=(x-X)/(x+X);f=Z*(1+c*Z)
fss=H*f.diff(x,2)+H.diff(x)*f.diff(x)/2
fn=sp.lambdify((x,q,k,X,w,L,eta,c),[H,H.diff(x),g,V,V.diff(x),f,f.diff(x),fss,fss.diff(x),F],'numpy',cse=True)
def radial(q,e,w,a,index):
    k=1-q-a*a;D=1-q
    X=max(np.roots([2*k,2+2*D+2*k,0,-8]).real)
    L=spectrum(q,e*a*w)[index]
    eta,c=(1.,.4) if q<=.85 else (.1,1/3)
    par=q,k,X,w,L,eta,c
    l,r=.6,6.
    def rhs(x,u,original):
        H,h,g,V,*_=fn(x,*par)
        T=D*x+2;y=x+2
        if original:
            F=y**3/x-q*y*y-a*a*(x+2/D)*(x-2*q/D)
            A=(w*w*F-L*L+9/(4*q)+(2*np.sqrt(q)*L-3*e)/T)/(x*y)
            B=1/x-D/T+(1-3*e)/y
        else:A,B=(w*w-V)/H,h/(2*H)
        return (u[1],-B*u[1]-A*u[0])
    def rho(x):
        H,h,g,*tail=fn(x,*par)
        return (x*(x+2)*tail[-1])**.25/np.sqrt((x+2/D)*(x+2)**(3*e)),g-D/(2*(D*x+2))-3*e/(2*(x+2))
    t=np.linspace(l,r,201); solutions=[]
    for orig in [True,False]:
        a0,b0=rho(l)
        sol=solve_ivp(rhs,[l,r],[1.,.3] if orig else [a0,a0*(.3+b0)],args=(orig,),method='DOP853',rtol=2.e-13,atol=1.e-14,t_eval=t)
        assert sol.success
        solutions.append(sol.y[0]*rho(t)[0] if orig else sol.y[0])
    err=np.max(abs(solutions[0]-solutions[1]))/np.max(abs(solutions[0]))
    def current(x):
        H,h,g,V,Vx,f,fx,fss,fssx,F=fn(x,*par)
        u=np.exp((1j-.22)*x);p=np.sqrt(H)*(1j-.22)*u
        src=(H*(1j-.22)**2+h/2*(1j-.22)+w*w-V)*u
        I=2*fx*abs(p)**2+(-f*Vx-.5*fssx)*abs(u)**2
        force=(src*np.conj(2*f*p/np.sqrt(H)+fx*u)).real
        B=f*(abs(p)**2+(w*w-V)*abs(u)**2)+fx*np.sqrt(H)*(p*np.conj(u)).real-fss/2*abs(u)**2
        return I+force,B
    integral=wt@current((l+r)/2+(r-l)/2*v)[0]*(r-l)/2
    return err,rel(integral,current(r)[1]-current(l)[1])
errors=[radial(q,e,1.3,np.sqrt(.55*(1-q)),idx) for q in [.3,.84,.91,.985] for e in [-1,1] for idx in [36,37]]
print('16 IVP and forced-current comparisons maxima',np.max(errors,axis=0))
assert np.max(errors)<1.e-9
