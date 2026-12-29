"""Numerical acceptance tests following the six independent replay stages."""
import re
from pathlib import Path
import numpy as np
from decimal import Decimal as D, getcontext
getcontext().prec=100
def read(name): return Path(name).read_text()
def require(value, name):
    if not value: raise ArithmeticError(name)
    print('PASS', name)
def log(name): return read('logs/'+name+'.log')
p=log('polar')
require('PASS background' in log('backgrounds') and 'export input inclusion PASS' in log('backgrounds'), 'background inclusions')
for line in read('reference/bondi.log').splitlines():
    if line.startswith(('ell=','|det|','uu ur','Dipole scalar','ell 2 raw','ell 1 raw')):
        require(line in p,line.split('[')[0])
require(log('signs')==read('reference/symmetry.log'),'symmetric axial currents')
ind=log('independent')
require('PASS strict inclusion finite problem 224' in ind,'finite interval Newton')
require('Weyl entries 54 scale intersection' in ind,'common curvature scale')
raw=re.search(r'max raw 4D residual 164 2 0 \[(.*?)\]',ind)
require(max(map(float,raw[1].split(', ')))<3.13e-47,'sampled Ricci and scalar residuals')
obs=[float(t) for t in re.findall(r'pure gauge obstruction 1 . \[(\S+)',ind)]
require(len(obs)==2 and obs[0]<3e-50 and .141<obs[1]<.142,'trace gauge test')
err=re.search(r'dipole 0 max errors .*?\[([^\]]+)\]',ind)
require(max(map(float,err[1].split()))<3e-44,'gauge generator')
adm=re.search(r'N 400 tau .*?phi (\S+) (\S+) abs ratio k (\S+)',ind)
require(max(map(float,adm.groups()[:2]))<3e-12 and float(adm[3])>1,'annular ADM evolution')
for l,n,j,name,k in [(1,164,1,'dipole',44),(2,188,0,'growth',51)]:
    z=list(map(D,read('polar/'+name+'.seed').split()))
    def pair(N): return list(map(D,read(f'covariant/mode{l}_{N}_9_{j}.dat').splitlines()[0].split()))
    require(all(int(a*10**k)==int(b*10**k) for a,b in zip(z,pair(n))),f'degree {l} first {k} fractional digits')
    q=pair(224)
    if l==2:
        box=re.findall(r'\[([\d.]+) \+/- (\S+?)\]',ind.split('s enclosure ')[1].splitlines()[0])
        require(len(box)==2 and sum((abs(a-D(b))+D(r))**2 for a,(b,r) in zip(z,box))<D('1e-108'),'finite quadrupole disk')
    require(sum((a-b)**2 for a,b in zip(z,q))<D('1e-98' if l==1 else '1e-108'),f'degree {l} refined comparison')
wave=np.loadtxt('polar/.build/wave.dat')
t,y=wave[wave[:,0]>=28].T
Z=np.exp(complex(*map(float,z))*t)
A=np.stack([Z.real,Z.imag],axis=1)
v=np.linalg.lstsq(A,y,rcond=None)[0]
err=np.linalg.norm(np.einsum('ij,j->i',A,v)-y)/np.linalg.norm(y)
require(err<1e-4,'fixed-rate pulse fit')
print('relative error',err)
