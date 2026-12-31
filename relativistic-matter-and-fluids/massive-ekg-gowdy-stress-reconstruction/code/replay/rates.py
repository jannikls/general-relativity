"""Linear-response rate brackets and same-data massless controls."""
if not __debug__:
    raise SystemExit("Assertions required; remove -O")
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import jv, yv
from coupled_pde import L, MU, pulses, compare

def rate_brackets(nmodes, tol):
    k = 2*np.pi*np.arange(1,nmodes+1)/L
    def omega2(s):
        return k*k+MU**2/np.sqrt(s)+.25/s**2
    def fun(s,q):
        return np.r_[q[nmodes:],-omega2(s)*q[:nmodes]]
    # Integrate the low modes. The monotone-energy tail estimate applies from s=1.
    end = 256.
    sol = solve_ivp(fun,(1.,end),np.r_[np.zeros_like(k),np.ones_like(k)],
                    rtol=tol,atol=.01*tol,method='DOP853',t_eval=[end])
    assert sol.success
    y,p = np.split(sol.y[:,-1],2)
    high = p*p+omega2(end)*y*y
    low = high*k*k/omega2(end)
    assert (low>0).all() and (high<=1+tol*100).all()
    B = omega2(end)
    dB = -.5*MU**2/end**1.5-.5/end**3
    # z = B^(1/4) y, d tau/ds = sqrt(B). Bound the remaining change in log action.
    action = np.sqrt(B)*y*y+(p+dB*y/(4*B))**2/np.sqrt(B)
    remainder = -dB*(5*(B-k*k)/(16*k**5)+1/(4*k**3))
    lower = np.maximum(low,k*action*np.exp(-remainder))
    upper = np.minimum(high,k*action*np.exp(remainder))
    assert np.all(lower<upper)
    return lower,upper

def run():
    lo,hi = rate_brackets(16,2e-12)
    l2,h2 = rate_brackets(12,2e-10)
    assert max(abs(hi[:12]-h2))<5e-7 and max(abs(lo[:12]-l2))<5e-7
    rows,control = [],[]
    for n in (2,3):
        v,wt = pulses(n,4096)
        k = 2*np.pi*np.arange(1,v.shape[1]//2)/L
        spec = abs(np.fft.rfft(v)[:,1:-1]/v.shape[1])**2
        a = np.pi*k/2*(jv(0,k)**2+yv(0,k)**2)
        r0 = np.einsum('ij,j->i',spec,a)
        lower = np.einsum('ij,j->i',spec[:,:len(lo)],lo)
        upper = np.einsum('ij,j->i',spec[:,:len(hi)],hi)+spec[:,len(hi):].sum(axis=1)
        for i in range(len(wt)):
            rows.append(dict(n=n,branch=i,massless=r0[i],linear_massive_lower=lower[i],
                             linear_massive_upper=upper[i]))
        beta = 2*(np.dot(wt,r0)-r0.min())
        assert beta>0
        # The massless solver gives exactly the shared logarithm up to integration error.
        for t,wt,o in compare(n,n*96,[12.,48.,96.],mu=0.,cfl=1.):
            assert abs(o['delta_h']).max()<1e-10 and o['field_diff']<1e-10
            assert o['B'].min()>=1-1e-10
            control.append(dict(n=n,t=t,B0=o['B'][n*12],logB0_over_t=np.log(o['B'][n*12])/t,
                                predicted_rate=beta))
    return rows, control
