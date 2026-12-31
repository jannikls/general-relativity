"""Mutation of the angular density only. Keep the physical signed radial transmissions."""
import subprocess,sys
from pathlib import Path
import numpy as np
from analyze import leg,math
src=Path('src/modes.cpp').read_text()
assert src.count('auto mu=mat.moments();')==1
Path('scratch/wrong.cpp').write_text(src.replace('auto mu=mat.moments();','auto mu=Angular(0,l,m,a*w).moments();'))
subprocess.run(['c++','-O3','-std=c++17','-pthread','scratch/wrong.cpp','-o','scratch/wrong'],check=True)
raw=subprocess.check_output(['scratch/wrong','3'],input='0.8727 2 14 12 wrong\n0.8727 4 14 12 wrong\n',text=True)
a=.8727;s=math.sqrt(1-a*a);q=s*s*(1-s)/(4*(1+s));n=17;L=np.arange(0,2*n,2);H=np.diag(L*(L+1)+s-q)
for j,l in enumerate(L):
 w=leg.legmulx(leg.legmulx([0]*l+[1]))[::2][:n]
 H[:len(w),j]+=q*w
mu=sum(np.array(row.split()[12:29],float) for row in raw.splitlines())
y=np.linalg.solve(H,-mu*(2*L+1)/math.pi)
yp,ye=y.sum(),leg.legval(0,np.column_stack((y,np.zeros(n))).ravel())
print('wrong scalar basis, pg at .8727: pole, equator, signed difference',yp,ye,yp-ye)
assert yp<ye
