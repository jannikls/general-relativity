"""Generate 3D twist candidates. All coefficients are untrusted."""
from propose import *
from scipy.special import lpmv
from math import factorial
def wave(e,N,L,K):
    nv=2*L+8; nt=4*K+8
    alpha=np.sqrt(15)*e/20
    z,w=np.polynomial.legendre.leggauss(nv)
    z=np.repeat(z,nt);w=np.repeat(w/(2*nt),nt)
    ph=np.tile((np.arange(nt)+.5)*np.pi/nt,nv)
    modes=[(l,k) for k in range(K+1) for l in range(2*k+k%2,L+1,2)]
    norm=np.array([np.sqrt((2 if k else 1)*(2*l+1)*factorial(l-2*k)/factorial(l+2*k)) for l,k in modes])
    B=np.array([lpmv(2*k,l,z)*np.cos(k*ph) for l,k in modes]).T*norm
    q=1-z*z; H=q*np.cos(ph)
    src=(9*q+4*alpha**2*(q-H*H)+12*alpha*z*H)/16
    rad=[radial((A(2*i+1)/(4*N)).cos_pi(),N) for i in range(N)]
    V,D,T=[floats(Mat([r[k] for r in rad])) for k in (1,2,3)]
    d=np.array([float(r[0]) for r in rad])
    V0=np.column_stack([d,V[:,:-1]]); D0=np.column_stack([-2*np.ones(N),D[:,:-1]])
    S=np.outer(d**2,src); c=np.zeros((N,len(modes)));c[0,0]=.06
    for i in range(90):
        v=V@c;v[:,0]=V0@c[:,0];f=1+v@B.T
        pot=7*(S*f**-8)@w
        rhs=((-S*f**-7-pot[:,None]*(f-1))*w)@B
        cc=np.array([np.linalg.solve(D-4*l*(l+1)*T-pot[:,None]*V if l else D0-pot[:,None]*V0,rhs[:,j]) for j,(l,k) in enumerate(modes)]).T
        diff=np.max(abs(c-cc));c=cc
        if diff<5.e-16:break
    print(e,N,L,K,i,diff,1+4*c[0,0],max(abs(c[-1])),max(abs(c[:,-1])))
    save('wave%d'%e,[e,N,L,K],(c*norm).tolist())
if __name__=='__main__':wave(*map(int,sys.argv[1:]))
