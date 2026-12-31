from input import data,upper,cls,dim,arb,fmpq,Path,sys
from flint import acb,acb_mat
from collections import Counter
# Weyl x center orbits, grid n> pP+4 throughout.
P=9
n=96
def point(t):
    return acb((arb(2*t)/n).cos_pi(),(arb(2*t)/n).sin_pi())
z=list(map(point,range(n)))
grid=Counter()
for i in range(n):
    for j in range(n):
        k=(-i-j)%n
        if len({i,j,k})==3:
            grid[min(tuple(sorted((x+y)%n for x in (i,j,k))) for y in range(0,n,n//3))]+=1
w=[];h=[]
for (i,j,k),m in grid.items():
    a,b,c=z[i],z[j],z[k]
    w.append(abs((a-b)*(b-c)*(a-c))**2*m/(6*n*n))
    A=a+b+c;B=A.conjugate()
    L={-2:acb(0),-1:acb(0),0:acb(1)}
    for t in range(1,P+2):L[t]=A*L[t-1]-B*L[t-2]+L[t-3]
    h.append(L)
assert sum(w).contains(1)
print('points',len(w),flush=True)
def moment(u,e3,c):
    terms={r:v*dim(r) for r,v in u.items() if sum(r)<=P and cls(3,r)==c}
    eps=e3+sum(v*dim(r)**3 for r,v in u.items() if sum(r)>P and cls(3,r)==c)
    l=[[L[p+q]*L[q]-L[p+q+1]*L[q-1] for p,q in terms] for L in h]
    v=acb_mat(l)*acb_mat([[x*a for x in b] for a,b in zip(terms.values(),zip(*l))])
    s=[arb(0)]*5
    for i,x in enumerate(w):
        for j in range(i+1):
            t=abs(v[i,j])**2; a=x*w[j]*(1 if i==j else 2)
            for k in range(5):a*=t;s[k]+=a
    return [upper(a.root(2*i+2)+eps) for i,a in enumerate(s)]
for b in sys.argv[1:]:
    u,r,e=data(fmpq(int(b),1000))
    with open('nodes/'+b+'/high','w') as f:
        print(5,file=f)
        for k,t in enumerate(zip(moment(u,e,0),moment(u,e,1))):print(2*k+2,*t,file=f)
    print(b,flush=True)
