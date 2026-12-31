"""A nonlinear spatial Fourier doublet with a homogeneous, evolving metric."""
if not __debug__:
    raise SystemExit("Assertions required; remove -O")
import mpmath as mp
import numpy as np
from coupled_pde import solve,L

def reference(digits,degree):
    # Half weight per field. Both have the same scalar amplitude f.
    # Integrate u and log lapse h directly, instead of p and log speed.
    with mp.workdps(digits):
        k = 4*mp.pi/12
        def ode(t,y):
            f,u,H,h = y
            s = 1+t
            c2 = mp.exp(2*(h-H))
            N2 = mp.exp(2*h)/mp.sqrt(s)
            kin = s*(u*u+c2*k*k*f*f)/4
            pot = s*N2*f*f/4
            return [u,-(1/s+2*pot)*u-(c2*k*k+N2)*f,kin+pot,kin-pot]
        solution = mp.odefun(ode,0,[mp.mpf(0),mp.mpf('0.8'),mp.mpf(0),mp.mpf(0)],
                             tol=mp.mpf(10)**(-digits+12),degree=degree)
        return solution(3)

def check():
    a,b = reference(36,24),reference(48,32)
    with mp.workdps(48):
        change = max(abs(x-y) for x,y in zip(a,b))
        print("Doublet arbitrary precision change",mp.nstr(change,6),flush=True)
        assert change<mp.mpf('1e-20')
    f,u,H,h = map(float,b)
    N = 192
    k = 4*np.pi/L
    x = L*np.arange(N)/N
    basis = np.array([np.cos(k*x),np.sin(k*x)])
    y,obs = next(solve(.8*basis,np.array([.5,.5]),1.,[3.],cfl=.4))
    exact = np.vstack([f*basis,u*np.exp(H-h)*basis,k*f*np.array([-basis[1],basis[0]]),
                       np.full(N,H),np.full(N,h-H)])
    err = np.max(abs(y-exact))
    print("Nonlinear massive doublet max error",err,flush=True)
    assert abs(H-h)>.05 and max(err,obs['momentum'],obs['grad'])<1e-10
    return [dict(t=3,phi=mp.nstr(b[0],26),u=mp.nstr(b[1],26),H=mp.nstr(b[2],26),
                 h=mp.nstr(b[3],26),reference_change=mp.nstr(change,8),pde_error=err)]

if __name__ == '__main__':
    print(check())
