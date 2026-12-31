from build import *
from samples import path
for n in [5,6]:
 B=readrow(next(x for x in path(n) if int(x[0])<=8976670000<=int(x[1])))
 w,A=map(complex,center(B,R('.897667')))
 with open('vertical%d.csv'%n,'w') as f:
    l=0
    while l<8450:
        u=min(8450,l+int((8630-l)/4))
        h=(u-l)/2000000
        w,A,p,t,g=pr.root(w,A,.897667+1j*(l+u)/2000000,n)
        d=h*(1+abs(p))
        csv.writer(f).writerow([l,u]+sum(map(fmt,[w,A,p,t,g]),[])+[d,2*d])
        l=u
