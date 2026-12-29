from blind_bg import *
import sys
ctx.prec=220
for num in sys.argv[1:]:
 n,c=map(int,num.split(','))
 data,p=solve(n,c,True,it=4)
 print(n,c,p[-1],1/p[2*n+1],p[0],p[3*n+2],flush=True)
 with open(f'bg{n}_{c}.dat','w') as f:
    for v in p:print(v.str(65,radius=False),file=f)
