"""Generate the normalized angular flux and area slope for the two models."""
if not __debug__:
    raise RuntimeError("Enable assertions")
from order_chi2_binding import box
from axial_l1_solve import driven
import numpy as np
r = np.linspace(0,5,213)
columns = [r]
for q in (10,100,1000):
    y,_ = driven(q,test=True)
    _,_,W,V = y(r)
    J = -W-2*V
    assert abs(J[-1]-1)<1e-10
    slope = []
    end = box(q,tol=1e-10,profile=slope)
    assert slope[0]==0 and abs(slope[-1]-end[1])<1e-12
    assert np.max(np.diff(slope))<0
    columns.extend([J,slope])
print('rho,flux10,slope10,flux100,slope100,flux1000,slope1000')
for row in zip(*columns):
    print(','.join(format(t,'.12g') for t in row))
