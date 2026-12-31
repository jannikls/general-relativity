import ctypes as c, numpy as np,sys,json
from scipy.optimize import minimize
lib=c.CDLL('./grad.so'); run=lib.run; run.restype=c.c_double
run.argtypes=[c.c_int]*3+[np.ctypeslib.ndpointer('float64',flags='C_CONTIGUOUS')]*4
n,K,J,it=map(int,sys.argv[1:5]); out=sys.argv[5]
pi=np.pi
L=2*K+1; A=L**2
def grid(k): return np.indices((2*k+1,)*2).reshape(2,-1)-k
ij=grid(K); g=ij*(2*pi/n); active=np.any(ij%n!=0,axis=0)
def core(B):
 # Gaussian theta projector, twisted convolution of the two vector factors
 i,j=grid(B)
 d=np.arange(-7,8)
 a,b=np.meshgrid(d,d,indexing='ij')
 D=128
 F=np.zeros((D,D))
 F[a,b]=np.exp(-pi*n/2*(a*a+b*b))*(-1.)**(n*a*b)
 inv=np.fft.ifft2(1/np.fft.fft2(F)).real
 P=np.zeros(len(i))
 for u in range(-B//n-4,B//n+5):
  for v in range(-B//n-4,B//n+5):
   P+=inv[u,v]*np.exp(-pi/(2*n)*((i-n*u)**2+(j-n*v)**2))*(-1.)**(u*j-v*i-n*u*v)/n
 P[np.logical_and(i%n==0,j%n==0)]=0
 return P
def bracket(x,y,B):
 from scipy.signal import fftconvolve
 # returns 2 sin(a wedge b) x_a y_b to cutoff B
 L=2*B+1; g=grid(B); r=np.zeros((L,L))
 for a in range(2*n):
  for b in range(2*n):
   s=2*np.sin(pi/n*(a*g[1]-b*g[0]))
   r+=fftconvolve(np.where((g[0]%(2*n)==a)&(g[1]%(2*n)==b),x,0).reshape(L,L),(y*s).reshape(L,L),'same')
 return r.ravel()
B=16; P=core(B); G=grid(B)*(2*pi/n)
def cut(x): return x.reshape(2*B+1,-1)[B-K:B+K+1,B-K:B+K+1].ravel()
h0=cut(P); a0=np.array([cut(bracket(P,t*P,B)) for t in G])
R=(float(sys.argv[6]) if len(sys.argv)>6 else 1.2*n); nodes=np.round(R*np.sinh(np.linspace(0,2.4,J+1))/np.sinh(2.4),6)
r0=nodes[:-1,None]; dr=np.diff(nodes)[:,None]
s,w=np.polynomial.legendre.leggauss(5);s=(s+1)/2;w/=2
r=(r0+dr*s).ravel(); w=(dr*w).ravel()
D=2*J+1; nr=len(r)
T=np.empty((2,nr,D)); dT=np.empty_like(T)
for j in range(J):
 for a in range(2):
  b=np.eye(D)[2*j:2*j+3]
  if j==0 and a==0: b[1]=.75*b[0]+.25*b[2]
  T[a,j*5:(j+1)*5]=np.array([(1-s)*(1-2*s),4*s*(1-s),s*(2*s-1)]).T@b
  dT[a,j*5:(j+1)*5]=np.array([4*s-3,4-8*s,4*s-1]).T@b/dr[j]
W=np.array([w/r,w*r])
Rmat=np.array([(z.T*u)@z for z,u in zip(dT,W)])
Mass=np.array([(z.T*u)@z for z,u in zip(T,W)])
T=T[[0,1,1]]; Rmat=Rmat[[0,1,1]]
# precondition by approximate inverse stiffness
H=[];offset=[]
for a in range(3):
 mask=np.arange(D-1)[(2 if a==0 else 0):]
 E=np.eye(D)[:,mask]
 m=0 if a==0 else 1
 M=Rmat[a]+np.sum(g*g,axis=0)[:,None,None]*Mass[m]
 V=E@np.linalg.inv(np.linalg.cholesky(E.T@M@E).transpose(0,2,1))@E.T
 H.append(V)
H=np.array(H)
rr=np.sort(np.r_[nodes,(nodes[:-1]+nodes[1:])/2])*2/n
x0=np.stack([h0*np.exp(-3*rr[:,None]**1.5),*[a*np.exp(-3*rr[:,None]) for a in a0]],0)
x0[:,-1]=0
def decode(z):
 a=(H@z.reshape(3,A,D,1))[...,0].transpose(0,2,1)
 return x0+a*active
def obj(z):
 p=decode(z)
 vals=(T@p).transpose(1,0,2).copy()
 dv=np.zeros_like(vals)
 S=run(n,K,nr,g,W,vals,dv)
 d=Rmat@p
 S+=np.sum(p*d)
 der=T.transpose(0,2,1)@dv.transpose(1,0,2)+2*d
 grad=(H.transpose(0,1,3,2)@(der*active).transpose(0,2,1)[...,None]).ravel()
 return S*pi,grad*pi
z=np.zeros(H.shape[:-1]).ravel()
print(n,K,J,len(z),obj(z)[0],flush=True)
res=minimize(obj,z,jac=True,method='L-BFGS-B',options=dict(maxiter=it,maxcor=10,ftol=1e-14,gtol=1e-9))
p=decode(res.x)
print(res.nit,res.fun,res.message,flush=True)
p[0]=(p[0]+p[0,:,::-1])/2;p[1:]=(p[1:]-p[1:,:,::-1])/2
p[0,1]=.75*p[0,0]+.25*p[0,2]
json.dump(dict(n=n,K=K,r=nodes.tolist(),p=p.round(13).tolist()),open(out,'w'))
