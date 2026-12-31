"""Illustration data. Run from the archive root after installing SciPy."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import kv
sys.path.insert(0,'src')
from compare import solve,samples
folder=Path('figures')
for w in (-8,8):
    get=solve(w,1e-6,True)
    times=np.r_[np.linspace(.001,.6,270),np.linspace(.6005,.70,210),np.linspace(.7001,1.5,450)]
    curve=np.array([get(t) for t in times])
    nodes=samples('decay',w)
    np.savetxt(folder/f'curve{w}.dat',curve[:,[0,1,2]],fmt='%.11g')
    np.savetxt(folder/f'nodes{w}.dat',nodes[1:,[1,3,5]],fmt='%.11g')
x=np.sort(np.r_[np.geomspace(.25,256,450),11.69])
t=np.sqrt(-2j*x)
def j(n):return 2*t**(n+1)*kv(n+1,2*t)
f=-x*j(2).real+j(3).imag+(j(4).real-24)/(2*x)
assert abs(f[x==11.69][0]+2.694694971652743)<1e-10
np.savetxt(folder/'response.dat',np.c_[x,f],fmt='%.11g')
