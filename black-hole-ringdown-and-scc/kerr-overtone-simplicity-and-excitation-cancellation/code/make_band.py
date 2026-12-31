from band import *
from build import pr,fmt
with open('bandpaths.csv','w') as f:
 for n in (5,6):
    for k in range(8952500,9010000,5000):
        a=k/10**7
        B=readrow(next(x for x in path(n) if int(x[0])<=k*1000<=int(x[1])))
        w,A=map(complex,center(B,R(k)/10**7))
        w,A,p,q,g=pr.root(w,A,a,n)
        row=[str(x) for x in [k*1000-20100000,k*1000+20100000,640,n,140]]+sum(map(fmt,[w,A,p,q,g]),[])+['0.007','0.012']
        D=readrow(row)
        print(n,k,D[10].str(3),logbound(D,R('.002')).str(4),flush=True)
        csv.writer(f).writerow(row)
