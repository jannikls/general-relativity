# are the certified level tables upper bounds of the true densities, and which rows are inflated?
import glob
from spot2 import lev
import numpy as np
XT=sorted([float(x) for x in l.split()] for f in glob.glob('exc[AB]?.txt') for l in open(f));bad=0;infl=0;n=0;worst=0
for r in XT[::5]:
    for c in (r[0],(r[0]+r[1])/2,r[1]):
        w,g=lev(c);J=(len(r)-3)//2
        for j in range(J):
            n+=1;q=w[j]+6*c;gg=g[j]/(2*c)
            if q<r[2+2*j]-1e-7 or gg>r[3+2*j]+1e-7: bad+=1
            if r[3+2*j]>1.5*gg: infl+=1;worst=max(worst,r[3+2*j]/gg)
print('certified level table vs floating truth: %d entries, violations %d, entries inflated by >1.5x: %d (max factor %.1f)'%(n,bad,infl,worst))
