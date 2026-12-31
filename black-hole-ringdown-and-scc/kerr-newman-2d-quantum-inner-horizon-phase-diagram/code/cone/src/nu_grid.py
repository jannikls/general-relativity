"""Numerical audit of the supplied long double solver, no enclosure."""
from math import sqrt
import subprocess as sp, re
from concurrent.futures import ThreadPoolExecutor
def flux(d,a,j,n):
    line=sp.check_output(['./nu','t',str(d),str(a),str(j),str(n)],text=True).strip()
    return float(re.search(' C=([^ ]+)',line)[1]),line
def grid(task):
    q,a,j,n=task
    d=sqrt(1-q*q) if not a else q
    v,line=flux(d,a,j,n)
    return f'2jmax={j} nodes={n} '+line
if __name__=='__main__':
    for d in ['0.00001','0.000001']:
        print(sp.check_output(['./nu','g',d,'0.8'],text=True),flush=True)
    t=[(q,0,j,n) for q in [.8,.9,.94,.97,.98,.982,.98238,.983,.985,.992,.998] for j,n in [(5,10),(9,14)]]
    t += [(d,x,j,n) for d,b,h in [(.0001,1.7384,.0002),(.01,1.847,.002),(.02,1.96,.01),(.05,2.37,.02),(.1,2.3,.02)] for x in (b-h,b,b+h) for j,n in [(5,10),(9,14)]]
    d=sqrt(1-.979**2-.18**2)
    t += [(d,.18/d,9,14),(.1,1.8,9,14)]
    with ThreadPoolExecutor(4) as w:
        for x in w.map(grid,t):print(x,flush=True)
