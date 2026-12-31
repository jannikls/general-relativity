if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as F
import sys
from pathlib import Path
for d in sys.argv[1:]:
 def read(n):return [list(map(F,l.split())) for l in open(Path(d)/(n+'.txt'))]
 a=read('credit');b=read('negative');c=read('charges')
 for k in (0,1,3,4,5,6):
  values=[(int(x[4]-y[4]-y[5]-c[2*i+1][-1]-k*c[2*i][-1]),i) for i,(x,y) in enumerate(zip(a,b))]
  print(d,k,sorted(values)[:4])
 for p in (F(32,100),F(44,100)):
  print('upper',max((float(z[-1]/(z[1]**3*(1+z[1]**2))),int(z[0]))for z in c[130:] if z[1]>=p))
 print('used',sum(x[3] for x in a),sum(x[3] for x in b))
