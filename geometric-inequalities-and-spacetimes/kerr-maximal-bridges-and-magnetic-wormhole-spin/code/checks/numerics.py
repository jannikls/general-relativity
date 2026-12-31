"""Independent Legendre and Chebyshev solutions of the two boundary problems."""
import numpy as np
from numpy.polynomial import legendre as leg, chebyshev as cheb
from scipy.optimize import root,brentq
if not __debug__: raise RuntimeError("Enable assertions")
pi=np.pi
def dot(a,b):
    return np.einsum(('ij' if a.ndim==2 else 'j')+','+('jk' if b.ndim==2 else 'j'),a,b)
def kerr(a,n):
    x,w=leg.leggauss(4*n+16)
    P=1-x*x
    q=a*a
    d=1-q
    modes=[leg.Legendre.basis(2*i) for i in range(n)]
    B,G=[np.array([f.deriv(k)(x) for f in modes]) for k in (0,1)]
    def val(c):
        y=dot(c,B)
        p=dot(c,G)
        r=1+d*y
        S=r*r+q*x*x
        C=1-d*(y*y+P*p*p)
        v=np.sqrt(S*C)
        return dot(B,w*(r*C-y*S)/v)-dot(G,w*P*p*S/v),2*pi*np.sqrt(d)*(dot(w,v)),C.min()
    sol=root(lambda c:val(c)[0],np.r_[.5,np.zeros(n-1)],tol=1e-11)
    c=sol.x
    weak,F,cm=val(c)
    assert max(abs(weak))<1e-11 and cm>.7
    opt=brentq(lambda b:val(np.r_[b,np.zeros(n-1)])[0][0],0,.9)
    Fc=val(np.r_[opt,np.zeros(n-1)])[1]
    y=sum((m*z for m,z in zip(modes,c)),leg.Legendre([0]))
    r=1+d*y(1)
    pole=-2*y.deriv()(1)-y(1)+r*(1-d*y(1)**2)/(r*r+q)
    return np.array([r,1+d*y(0),F,Fc,cm,pole])
for a,ref in [(0,[1.5,1.5,3*np.sqrt(3)*pi,3*np.sqrt(3)*pi]),
              (.5,[1.398409930,1.404562270,13.795835458,13.795522111]),
              (.9,[1.122977435,1.131530266,6.484540809,6.483592308]),
              (.99,[1.014207481,1.015601269,2.041935864,2.041866415]),
              (.9999,[1.000144775,1.000159573,.203982769,.203982692])]:
    y=kerr(a,14)
    z=kerr(a,23)
    print(a,'pole eq F constant minC pole eqn',z,'refine',max(abs(y[:4]-z[:4])))
    assert max(abs(z[:4]-ref))<2e-8 and max(abs(y[:4]-z[:4]))<1e-10
    assert abs(z[-1])<1e-9 and (not a or z[2]>z[3])
# Solve all box fields by global Chebyshev differentiation, 0<=r<=5
# and a single linear system for each parity.
def box(q,n,lines):
    X=-np.cos(np.arange(n)*pi/(n-1))
    r=2.5*(1+X)
    I=np.eye(n)
    B=cheb.chebvander(X,n-1)
    D=dot(dot(B,np.vstack([cheb.chebder(I,axis=0),np.zeros(n)])),np.linalg.inv(B))/2.5
    D2=dot(D,D)
    f=1+r*r
    S=f[:,None]*D2
    a=q/(4*pi**2)
    t=np.array([0,1]) if lines else np.array([1,q])/(q+1)
    H=4*np.array([[1.,-1.],[-1.,1.]])+2*a*(1 if lines else 1-1/q**2)*np.outer(t,t)
    A=np.kron(np.diag([1,2]),S)-np.kron(H,I)
    for i in [0,n]:
        A[[i,i+n-1]]=0
        A[[i,i+n-1],i:i+n]=[I[0],D[-1]]
    b=np.zeros(2*n)
    b[n-1]=-1
    w,v=np.linalg.solve(A,b).reshape(2,n)
    W,V=dot(D,w),dot(D,v)
    if not lines:return np.array([w[-1],v[-1],-W[0]-2*V[0]])
    def twice(rhs,init):
        Y=D2.copy()
        Y[:2]=[I[0],D[0]]
        return np.linalg.solve(Y,np.r_[init,0,rhs[2:]])
    d=(w-v)**2/f
    u=a*v*v/f
    s=(2*d+W*W/2)/3
    k=twice(-(2*d+u)/(3*f),W[0]**2/12+V[0]**2/6)
    h=twice(2*((u+W*W+V*V+2*d)/3-2*r*(dot(D,k))-4*k),0)
    M=np.kron(np.eye(2),S+2*r[:,None]*D)-np.kron([[8,-4],[-6,6]],I)
    b=np.r_[3*s-2*V**2/3+W**2/6,3*s+V*W-a*v*(v-w)/f]
    for i in [0,n]:
        M[[i,i+n-1]]=0
        M[[i,i+n-1],i:i+n]=[D[0],I[-1]]
        b[[i,i+n-1]]=0
    K,Z=np.linalg.solve(M,b).reshape(2,n)
    dl=(2*f*(dot(D2,K))+4*(u-d)/3)/6
    integral=cheb.chebint(np.linalg.solve(B,(dl-h/f)/f))
    tc=5*(cheb.chebval(1,integral)-cheb.chebval(-1,integral))
    return np.array([k[0],(dot(D,k))[-1],K[0],Z[0],tc,tc+np.arctan(5)*(h/f+s-dl)[-1]])
for q,ref in [(1,[-2.807018,-1.096491,1]),(10,[-2.671816,-.937133,.791751]),
              (100,[-2.298790,-.452025,.245666]),(1000,[-2.059080,-.098245,.049578])]:
    val=box(q,72,False)
    print(q,'finite q w,v,J',val)
    assert max(abs(val-ref))<5.1e-7
for q,ref in [(10,[.01767546,-.00852141,-.02832893,-.05070033,.03584359,.21201462]),
              (100,[.00183796,-.01152782,-.01517490,-.02334914,.00839478,.23433026]),
              (1000,[.00015377,-.00955132,-.01051625,-.01564498,.00900204,.21836700])]:
    y,z=box(q,56,True),box(q,80,True)
    print(q,'line k0,slope,k2,z,coord,clock',z,'refine',max(abs(y-z)))
    assert max(abs(y-z))<2e-8 and max(abs(z-ref))<1e-8
    assert z[1]<0 and z[-1]-.3*2/3*(5/26+25/26*np.arctan(5))<0<z[-1]
print('PASS')
