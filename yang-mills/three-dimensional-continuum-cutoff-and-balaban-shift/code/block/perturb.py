"""Generate axial torus incidence data. Compute one-loop coefficients over Q."""
from itertools import product,combinations
from pathlib import Path
from flint import fmpq as Q,fmpq_mat as Matrix
def geometry(L,mode):
    fine=[2*x for x in L]
    edges={}
    def kind(x,i):
        ones=[j for j in range(3) if x[j]%2]
        if i not in ones and all(j<i for j in ones):return 0 # tree
        if ones==[i]:return 1 # fixed coarse
        return 2
    for x in product(*map(range,fine)):
        for i in range(3):
            if kind(x,i)==2:edges[x,i]=len(edges)
    n=len(edges)
    def step(x,i):
        y=list(x);y[i]=(x[i]+1)%fine[i];return tuple(y)
    def a(e):
        x,i=e
        if i!=1 or kind(x,i)!=1:return 0
        j=x[0]//2
        if mode=='flat':return 1
        if mode=='diag':return (-1)**(j+x[2]//2)
        return (-1)**j if mode=='pi' else (1,0,-1,0)[j]
    rows=[]
    for x in product(*map(range,fine)):
        for i,j in combinations(range(3),2):
            es=[(x,i),(step(x,i),j),(step(x,j),i),(x,j)]
            rows.append([(edges.get(e,-1),a(e)) for e in es])
    assert n==14*L[0]*L[1]*L[2]
    return n,rows
sg=[1,1,-1,-1]
def calculate(L,mode):
    n,rows=geometry(L,mode)
    K=Matrix(n,n); b=Matrix(n,1)
    # Sum of squared coarse curls, using the averaged density for the half mode.
    A={x:(0 if mode=='flat' else 8 if mode=='diag' else 1 if mode=='half' else 4) for x in product(*map(range,L))}
    den=sum(A.values())
    for row in rows:
        f=sum(s*t for s,(_,t) in zip(sg,row))
        for s,(i,_) in zip(sg,row):
            if i>=0:
                b[i,0]-=s*f
                for h,(j,_) in zip(sg,row):
                    if j>=0:K[i,j]+=s*h
    P=K.inv();v=P*b
    C,D,E=[Matrix(n,n) for i in range(3)]
    tree=0
    for row in rows:
        c=[];f=Q(0)
        for s,(i,t) in zip(sg,row):
            y=v[i,0] if i>=0 else Q(t)
            c.append(f if s>0 else f-y)
            f+=s*y
        tree+=f*f
        for j,(r,_) in enumerate(row):
            if r<0:continue
            for k,(l,_) in enumerate(row):
                if l<0:continue
                g=sg[j]*sg[k];u=c[j]-c[k]+((1 if j<k else -1)*f/2)
                C[r,l]+=g*f*f
                if j!=k:D[r,l]+=g*u
                E[r,l]+=g*u*u
    assert D.transpose()==-D and C.transpose()==C and E.transpose()==E
    def inner(A,B):
        return sum(A[i,j]*B[j,i] for i in range(n) for j in range(n))
    W=P*D
    t=inner(P,C); z=inner(W,W)-inner(P,E)
    det=K.det()
    cert=[tree,t,z,det,den]
    norm=den or L[0]*L[1]*L[2]
    cert.extend([(N*N*z-Q(N*N-2,4)*t)/norm for N in [2,3]])
    name=''.join(map(str,L))+'_'+mode
    print(name, ' '.join(map(str,cert)))
    return name+' '+str(n)+' '+str(len(rows))+' '+' '.join(map(str,cert))+'\n'+''.join(' '.join(str(x) for pair in row for x in pair)+'\n' for row in rows)
def make():
    cases=[((1,1,1),'flat'),((2,2,2),'flat'),((2,2,2),'pi'),((2,2,2),'diag'),((4,2,2),'half'),((4,2,2),'pi'),((4,4,2),'half'),((4,4,4),'half')]
    return ''.join(calculate(L,mode) for L,mode in cases)
if __name__=='__main__':Path('cases.dat').write_text(make())
