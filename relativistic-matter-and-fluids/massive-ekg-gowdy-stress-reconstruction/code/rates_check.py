"""Cross-check the small-amplitude slopes via compact-support integration,
direct damped f dynamics, and the monotone energy bracket at s=1024."""
import csv
import numpy as np
from scipy.integrate import quad_vec, solve_ivp
from itertools import product
from scipy.special import hankel1
if not __debug__: raise RuntimeError("Enable assertions")
k=np.arange(1,33)*np.pi/6
s=1024.
def rhs(s,z):
    a,b=z.reshape(2,-1)
    return np.concatenate([b,-b/s-(k*k+1/np.sqrt(s))*a])
z=solve_ivp(rhs,[1.,s],np.r_[0*k,0*k+1],method='DOP853',rtol=3e-12,atol=2e-14,t_eval=[s])
assert z.success
a,b=z.y[:,-1].reshape(2,-1)
omega2=k*k+s**(-.5)+.25/s**2
upper=s*((b+a/(2*s))**2+omega2*a*a)
lower=upper*k*k/omega2
omega=np.sqrt(omega2)
slope=-.5*s**(-1.5)-.5/s**3
action=s*(omega*a*a+(b+a/(2*s)+a*slope/(4*omega2))**2/omega)
err_action=-slope*(.25/k**3+.3125*(omega2-k*k)/k**5)
zero=k*np.pi/2*abs(hankel1(0,k))**2
with open('replay/rates.csv') as file: target=list(csv.DictReader(file))
for n in [2,3]:
    half=5.4/n
    def shape(t): return np.exp(2.8*t*t/(t*t-1))
    v,err=quad_vec(lambda t: shape(t)*np.cos(half*np.r_[0.,k]*t),0,1,epsrel=2e-13)
    sq,err2=quad_vec(lambda t: shape(t)**2,0,1,epsrel=2e-13)
    v*=half/6
    for i,tail in enumerate(product([1,-1],repeat=n-1)):
        coeff=(.53-.063*np.arange(n))*np.array([1,*tail])
        spec=abs(v*sum(c*np.exp(-1j*np.r_[0.,k]*12*j/n) for j,c in enumerate(coeff)))**2
        remainder=(sq*half/6*sum(coeff**2)-spec[0])/2-sum(spec[1:])
        assert remainder>-1e-14
        r=target.pop(0)
        low=sum(lower*spec[1:])
        high=sum(upper*spec[1:])+max(0,remainder)
        massless=sum(zero*spec[1:])
        print(n,i,"mu=0",massless,"mu=1 monotone limits bracket",low,high,"remaining positive-mode power",remainder)
        al=sum(spec[1:]*k*action*np.exp(-err_action))
        ah=sum(spec[1:]*k*action*np.exp(err_action))+max(0,remainder)
        print("  adiabatic bracket",al,ah)
        assert low<=al<ah<=high
        assert float(r['linear_massive_lower'])-1e-10<al and ah<float(r['linear_massive_upper'])+1e-10
        assert abs(massless-float(r['massless']))<max(0,remainder)+1e-12
        assert low<float(r['linear_massive_upper']) and high>float(r['linear_massive_lower'])
assert not target
print('PASS')
