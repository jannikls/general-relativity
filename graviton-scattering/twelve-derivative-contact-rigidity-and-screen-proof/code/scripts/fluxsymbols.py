if not __debug__: raise SystemExit("Verification requires assertions.")
"""Full two-variable polynomial realizations. Normal symbols with star product.
Draws reproduce the two seeded experiments. No quotient or jet library imported."""
from flint import fmpq_mpoly_ctx
from random import Random
from math import factorial
R=fmpq_mpoly_ctx.get(('u','v','p'))
u,v,p=R.gens(); zero=0*p
def require(t):
    if not t: raise ArithmeticError
def compose(x,y):
    # exp(partial_p tensor partial_v)
    z=zero; j=0
    while x and y:
        z+=x*y/factorial(j)
        x=x.derivative(2);y=y.derivative(1);j+=1
    return z
def dagger(x):
    z=zero;j=0
    while x:
        z+=(-1)**j*x/factorial(j)
        x=x.derivative(1).derivative(2);j+=1
    # Need signs on both lowered and residual p powers.
    return R.from_dict({m:c*(-1)**m[2] for m,c in z.terms()})
def matrix(f):return tuple(tuple(f(i,j) for j in (0,1)) for i in (0,1))
def apply(M,fn):return matrix(lambda i,j:fn(M[i][j]))
def adj(M):return matrix(lambda i,j:dagger(M[j][i]))
def dt(M):return apply(M,lambda x:x.derivative(0))
def plus(M,N,s=1):return matrix(lambda i,j:M[i][j]+s*N[i][j])
def dot(M,N):return matrix(lambda i,j:sum((compose(M[i][l],N[l][j]) for l in (0,1)),zero))
def order(x,cap=0):
    return max([m[2] for m,c in x.terms() if m[0]<=cap]+[-1])
def peak(M,cap=0):return max(order(x,cap) for row in M for x in row)
Z=matrix(lambda i,j:zero)
def defect(J,H):
    require(plus(J,adj(J))==Z)
    return plus(plus(H,adj(H),-1),dt(J))
def move(M,i,q):
    J,H,G=M
    W=matrix(lambda r,s:(1+zero if r==s else q if i==r else zero))
    B=dot(adj(W),J)
    corr=dot(B,dt(W))
    def push(X):return plus(dot(adj(W),dot(X,W)),corr,-1)
    K,A,C=dot(B,W),push(H),push(G)
    require(defect(K,C)==Z)
    require(defect(K,A)==dot(adj(W),dot(defect(J,H),W)))
    return K,A,C
def experiment(seed):
    r=Random(seed)
    def draw():
        a,b,c,d=[r.randrange(-3,4) for _ in range(4)]
        return (a or 1)+b*v+u*(c+d*v)
    for it in range(5):
        ctl=it==4
        a,b=[(draw()*draw())**2 for _ in range(2)]
        e,f,h=[draw() for _ in range(3)]
        if ctl:a,b=1+zero,-1+zero
        J=matrix(lambda i,j:zero if i!=j else (compose(p,(a,b)[i])+(a,b)[i]*p)/2)
        H=matrix(lambda i,j:p**4 if ctl else h if i!=j else compose(p,(e,f)[i]*p)+(f,e)[i])
        G=plus(H,apply(dt(J),lambda x:x/2),-1)
        require(adj(H)==H and defect(J,G)==Z and (peak(defect(J,H))<0)==ctl)
        require(ctl or peak(defect(J,plus(H,apply(dt(J),lambda x:x/2))))>=0)
        M=J,H,G
        steps=[]
        for i in ([0,1] if ctl else [0,1,0]):
            q=sum(draw()*p**j for j in range(r.randint(2,3)))
            steps.append((i,q))
            M=move(M,i,q)
        start=peak(M[0],1),peak(M[1]),peak(M[2])
        for i,q in reversed(steps):
            A=M[0]
            # Certify each candidate IS the unique right quotient selected
            # from J alone, via the remainder and invertible leading coefficient.
            d=order(A[i][i],1)
            require(d==order(A[i][i]) and i==int(order(A[0][0],1)>order(A[1][1],1)))
            require(order(A[i][1-i],1)>=d)
            require(order(A[i][1-i]-compose(A[i][i],q),1)<d)
            M=move(M,i,-q)
        require(M==(J,H,G))
        end=[order(M[0][j][j],1) for j in (0,1)],peak(M[1]),peak(M[2])
        require(end==([1,1],4,4) if ctl else end==([1,1],2,2))
        print(seed,it,'control' if ctl else 'positive','old defect order',peak(defect(J,H)),'fixed identically zero','disguised',start,'certified moves',len(steps),'out',end)
for s in (1,2):experiment(s)
print('PASS all ten, polynomial conservation tested before and after each shear and inverse')
