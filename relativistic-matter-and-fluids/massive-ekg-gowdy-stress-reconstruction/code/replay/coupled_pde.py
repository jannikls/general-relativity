"""Periodic plane EKG in areal time. Realization and shared-metric solves."""
if not __debug__:
    raise SystemExit("Assertions required; remove -O")
import itertools
from math import comb
import numpy as np
from numba import njit
from scipy.integrate._ivp import dop853_coefficients as dop

L = 12.
MU = 1.0
# Explicit order-eight Dormand-Prince, fixed steps. Stage 12 is the update.
RK = np.ascontiguousarray(dop.A[:13, :12])
assert np.array_equal(RK[-1], dop.B)
C = dop.C[:13]
R = 8
D = np.array([(-1.)**(j+1)*comb(2*R,R-j)/comb(2*R,R)/j for j in range(1,R+1)])

def pulses(n, size):
    """Known disjoint C-infinity profiles. First sign fixed to +."""
    x = L*np.arange(size)/size
    profiles = []
    for i in range(n):
        z = ((x-i*L/n+L/2)%L-L/2)/(.45*L/n)
        q = np.zeros_like(z)
        inside = abs(z)<1
        q[inside] = (.53-.063*i)*np.exp(-2.8*z[inside]**2/(1-z[inside]**2))
        profiles.append(q)
    signs = np.array([(1,)+p for p in itertools.product((1,-1),repeat=n-1)])
    v = np.einsum('ij,jk->ik',signs,profiles)
    assert np.array_equal(v*v, np.broadcast_to(v[0]**2,v.shape))
    weights = np.arange(1.,len(v)+1)
    return v, weights/weights.sum()

def initial(v):
    # Rows phi, p=psi_t/c, w=psi_x for all fields followed by H and log c.
    y = np.zeros((3*len(v)+2,v.shape[1]))
    y[len(v):2*len(v)] = v
    return y

@njit
def derivative(a, out, scale):
    for i in range(a.size):
        val = 0.
        for j in range(1,R+1):
            hi, lo = i+j, i-j
            if hi>=a.size:
                hi -= a.size
            if lo<0:
                lo += a.size
            val += D[j-1]*(a[hi]-a[lo])
        out[i] = scale*val

@njit
def rhs(y, dy, s, mu2, wt, flux, invdx):
    m = wt.size
    for i in range(y.shape[1]):
        c = np.exp(y[-1,i])
        mass = mu2*np.exp(2*y[-2,i])/np.sqrt(s)
        kin, pot = 0., 0.
        for a in range(m):
            phi, p, w = y[a,i], y[m+a,i], y[2*m+a,i]
            flux[a,i] = c*w
            dy[a,i] = c*p
            kin += wt[a]*(p*p+w*w)
            pot += wt[a]*mass*phi*phi
            flux[m+a,i] = -p/s-c*mass*phi
        dy[-2,i] = .5*s*c*c*(kin+pot)
        dy[-1,i] = -s*c*c*pot
    for a in range(m):
        derivative(dy[a],dy[2*m+a],invdx)
        derivative(flux[a],dy[m+a],invdx)
        dy[m+a] += flux[m+a]

@njit
def advance(y, start, duration, count, mu, wt, length):
    dt = duration/count
    stages = np.empty((12,)+y.shape)
    z = np.empty_like(y)
    flux = np.empty((2*wt.size,y.shape[1]))
    for k in range(count):
        s = 1+start+k*dt
        rhs(y,stages[0],s,mu*mu,wt,flux,y.shape[1]/length)
        for i in range(1,13):
            z[:] = y
            for j in range(i):
                if RK[i,j]!=0.:
                    scale = dt*RK[i,j]
                    for a in range(y.shape[0]):
                        for b in range(y.shape[1]):
                            z[a,b] += scale*stages[j,a,b]
            if i<12:
                rhs(z,stages[i],s+dt*C[i],mu*mu,wt,flux,y.shape[1]/length)
        y[:] = z

def dx(f,length=L):
    k = 2*np.pi*np.fft.fftfreq(f.shape[-1],d=length/f.shape[-1])
    return np.fft.ifft(1j*k*np.fft.fft(f)).real

def avg(wt,a):
    return np.einsum("i,ij->j",wt,a)

def observables(y,t,mu,wt,length=L):
    assert np.isfinite(y).all()
    s = t+1
    H,l = y[-2:]
    phi,p,w = np.split(y[:-2],3)
    c = np.exp(l)
    b = np.sqrt(s)*np.exp(-2*H)
    M = mu**2*(avg(wt,(phi**2)))
    rho = (b*(avg(wt,(p*p+w*w)))+M)/2
    pr = rho-M
    j = b*(avg(wt,(p*w)))
    W = (b*(avg(wt,(p*p-w*w)))-M)/2
    theta = b/(c*s)**2
    k = theta/4
    K = 4*((W-k+M/2)**2+k*k+.5*((pr+k)**2+(rho-k)**2)-j*j)
    momentum = dx(H+l,length)-s*c*(avg(wt,(p*w)))
    grad = dx(phi,length)-w
    return dict(theta2=theta,K=K,Tyy=s*W,H=H,h=H+l,c=c,
                momentum=np.max(abs(momentum)),grad=np.max(abs(grad)))

def solve(v,wt,mu,times,cfl=.67,length=L):
    assert np.all(wt>=0) and abs(wt.sum()-1)<1e-14 and v.shape[1]>2*R
    y = initial(v)
    last = 0.
    for t in times:
        assert t>=last
        if t>last:
            count = int(np.ceil((t-last)*v.shape[1]/(length*cfl)))
            advance(y,last,t-last,count,mu,wt,length)
        last = t
        yield y.copy(),observables(y,t,mu,wt,length)

def compare(n,size,times,mu=MU,cfl=.67,scale=1.):
    v,wt = pulses(n,size)
    v *= scale
    runs = [solve(row[None,:],np.ones(1),mu,times,cfl) for row in v]
    runs.append(solve(v,wt,mu,times,cfl))
    for t, states in zip(times,zip(*runs)):
        ys,obs = zip(*states)
        a = {key:np.array([o[key] for o in obs]) for key in obs[0]}
        phi = np.array([y[0] for y in ys[:-1]])
        a['field_diff'] = abs(phi-ys[-1][:len(wt)]).max()
        a['B'] = (avg(wt,a['theta2'][:-1]))/a['theta2'][-1]
        a['delta_h'] = avg(wt,a['h'][:-1])-a['h'][-1]
        yield t,wt,a

if __name__ == '__main__':
    for t,wt,o in compare(2,384,[3,6,12,24,48]):
        print(t,'B range',o['B'].min(),o['B'].max(),'constraint',o['momentum'].max())
