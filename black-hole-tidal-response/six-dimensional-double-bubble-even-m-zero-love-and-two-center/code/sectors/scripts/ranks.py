"""Full coefficient matrices, exact rank sandwich. No collocation."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import geometry as g
from geometry import f,one,t,s,math,time,sys,Q
import sympy as sy
def matrix(E,l,m):
    N=2*l
    g.setup(tuple(one*x for x in E),m,N)
    a,b,c=E
    W=(t-a)*(s-a)*(t-c)*(s-c)
    H=[g.lit(1 if i<3 or i>5 else W,0,0,4 if 3<=i<=5 else 0,(i,0,0)) for i in range(8)]
    cols=[]
    def include(h,i,j,r=None,sign=1):
        col=[(h,i,j,1)]
        if r!=None and (r!=h or i!=j):col.append((r,j,i,sign))
        cols.append(col)
    for i in range(N+1):
        for j in range(N):
            if i+j<=3*l:include(0,i,j,1,-1)
    for h in [2,6,7,3]:
        odd=h in [2,3]
        for i in range(N+int(odd)):
            for j in range(i+int(not odd)):
                if i+j<=3*l:include(h,i,j,h,-1 if odd else 1)
    for i in range(N+1):
        for j in range(N+2):
            if i+j<=3*l+1:include(4,i,j,5,-1)
    rows=[]
    for eq in g.linearize(*H):
        # clear denominators in each PDE, convert the six derivative slots into shifts
        den=math.lcm(*(int(x.q) for p in eq.values() for x in p.coeffs()))
        slots=[[] for _ in H]
        for (h,r,z),p in eq.items():
            terms=[(int(i)-r,int(j)-z,int(x*den)) for (i,j,*_),x in p.terms()]
            slots[h].append((r,z,terms))
        R={}
        for q,col in enumerate(cols):
            for h,i,j,sgn in col:
                for r,z,terms in slots[h]:
                    coeff=sgn*math.perm(i,r)*math.perm(j,z)
                    if not coeff:continue
                    for x,y,w in terms:
                        key=i+x,j+y
                        if key not in R:R[key]=[0]*len(cols)
                        R[key][q]+=coeff*w
        rows.extend(r for r in R.values() if any(r))
    for rod,e,V in [(0,a,{0:1,6:-2,7:-4}),(1,c,{1:1,6:-4,7:-2})]:
        R=[[0]*len(cols) for _ in range(N+1)]
        for q,col in enumerate(cols):
            for h,i,j,sgn in col:
                if h in V:R[(j,i)[rod]][q]+=sgn*V[h]*e**((i,j)[rod])
        rows.extend(r for r in R if any(r))
    top=[q for q,((h,i,j,_),*tail) in enumerate(cols) if h in (6,7) and i+j==3*l]
    return f.fmpz_mat(rows),top
def recover(x,M,L):
    r,y=M,x
    d,w=0,1
    while y>L:
        k=r//y
        r,y=y,r-k*y
        d,w=w,d-k*w
    if not w or abs(w)>L:return None
    return (y,w) if w>0 else (-y,-w)
def exact(A,top):
    n=A.ncols()
    p=2**58
    M=1
    for _ in range(7):
        p=int(sy.prevprime(p))
        R,r=f.nmod_mat(A,p).rref()
        piv=[];k=0
        for i in range(r):
            while not R[i,k]:k+=1
            piv.append(k);k+=1
        if M==1:
            P=piv; F=sorted(set(range(n))-set(P))
            X=[[0]*len(P) for _ in F]
            prime=p
        if piv!=P:continue
        inv=pow(M,-1,p)
        for j,v in zip(F,X):
            for i,x in enumerate(v):v[i]=x+M*(((-int(R[i,j])-x)*inv)%p)
        M*=p
        L=math.isqrt(M//2)
        Z=f.fmpz_mat(n,len(F))
        for j,col in enumerate(X):
            y=[recover(x,M,L) for x in col]
            if None in y:break
            d=math.lcm(*(w for a,w in y))
            Z[F[j],j]=d
            for i,(a,w) in zip(P,y):Z[i,j]=a*(d//w)
        else:
            if A*Z!=f.fmpz_mat(A.nrows(),len(F)):continue
            assert all(Z[i,j]>0 if i==F[j] else Z[i,j]==0 for i in F for j in range(len(F)))
            rank=f.fmpz_mat([[Z[i,j] for j in range(len(F))] for i in top]).rank()
            assert rank==2
            print('size',A.nrows(),n,'witness prime',prime,'rank',r,'nullity',len(F),'AZ=0 free diagonal positive lead rank',rank,'CRT bits',M.bit_length())
            return len(F)
    raise ArithmeticError('no rational lift')
if __name__=='__main__':
    E=[(1,0,-1),(3,1,0)][int(sys.argv[1])]
    for l,ref in enumerate([[17],[42],[77,73],[123,119],[179,175,171]],2):
        for i,expected in enumerate(ref,1):
            t0=time.time()
            print('ends',E,'ell',l,'m',2*i,end=' ')
            assert exact(*matrix(E,l,2*i))==expected
            print('seconds',round(time.time()-t0,2))
