"""Prepare the independent integrator from the compact tables, offline."""
from pathlib import Path
import csv,numpy as np
p=Path('.work');p.mkdir(exist_ok=True)
with (p/'torques').open('w') as f:
 for r in list(csv.reader(open('data/torque.csv')))[1:]:print(r[0][3:7],*r[1:],file=f)
for n in ['angles','efficiency']:
 np.savetxt(p/n,np.loadtxt('data/'+n+'.csv',delimiter=',',skiprows=1))
