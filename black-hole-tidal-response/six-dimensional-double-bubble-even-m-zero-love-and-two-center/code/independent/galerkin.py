"""Independent magnetic calculation by weak Galerkin projection, exact polynomial residual and analytic moments."""
from flint import fmpq as Q,fmpq_mpoly_ctx,fmpq_mat,arb,arb_mat,ctx
from functools import cache
if not __debug__: raise SystemExit(2)
ctx.threads=1
R=fmpq_mpoly_ctx.get(['u','v'])
u,v=R.gens()
S=u+v
A=[x-x**3 for x in (u,v)]
W=A[0]*A[1]
def residual(P):
    # W S^7 L(P/S^5) via flux differentiation
    Z=-Q(25,4)*S**3*W*P
    for i in range(2):
        J=W*A[i]*(S*P.derivative(i)-5*P)
        Z+=S*J.derivative(i)-6*J
    return Z/W
def anti(i,j):return u**i*v**j-v**i*u**j
def singular(d):
    # one exact solve for the whole regularity condition
    f=[anti(k-j,j) for k in range(3,d+1,2) for j in range(k//2+1)]
    z=[residual(p) for p in f+[v-u]]
    keys=set(a for p in z for a,c in p.terms() if sum(a)<=d+1)
    mat,r=fmpq_mat([[p[a] for p in z] for a in sorted(keys)]).rref()
    assert r==len(f)
    T=u-v+sum(p*mat[i,r] for i,p in enumerate(f))
    assert {sum(a) for a,c in residual(T).terms()}=={d+3}
    return T
@cache
def ray(i,k):
    # integration by parts of x^i/(1+x)^k on [0,1]; pair (rational, log coefficient)
    if k==1:
        if i==0:return Q(0),Q(1)
        a,b=ray(i-1,1)
        return Q(1,i)-a,-b
    a,b=ray(i-1,k-1) if i else (0,0)
    return ((i*a-Q(2)**(1-k)+int(i==0))/(k-1),Q(i,k-1)*b)
def integral(P,k,offset=(0,0)):
    a=b=Q(0)
    for (i,j),q in P.terms():
        i,j=i+offset[0],j+offset[1]
        assert i+j+2>k
        c=q/(i+j+2-k)
        x,y=ray(i,k);z,w=ray(j,k)
        a+=c*(x+z);b+=c*(y+w)
    return arb(a)+arb(2).log()*b
@cache
def h(r):return Q(2,(r+2)*(r+4))
@cache
def g(r):return Q(8,(r+3)*(r+5)*(r+7))
def energy(i,j,k,l):
    a,b=i+k,j+l
    return i*k*g(a-2)*h(b)+j*l*g(b-2)*h(a)+Q(25,4)*(h(a+1)*h(b)+h(b+1)*h(a))
def run(bits,n,d):
    ctx.prec=bits
    T=singular(d)
    f=W*residual(T)
    ix=[(i,j) for k in range(1,n+1) for i in range(k//2+1,k+1) for j in [k-i]]
    # odd subspace, factors two cancel. No residual least squares.
    matrix=arb_mat([[arb(energy(i,j,k,l)-energy(i,j,l,k)) for k,l in ix] for i,j in ix])
    rhs=arb_mat([[integral(f,7,key)] for key in ix])
    coeff=matrix.mid().solve(rhs.mid(),algorithm='approx')
    H=sum(anti(*key)*coeff[i,0].mid().fmpq() for i,key in enumerate(ix))
    P=T+S**5*H
    Z=residual(P)
    assert min(sum(a) for a,c in Z.terms())>=8
    I=integral(W*P*Z,12)
    gap=integral(W*Z**2,15)*Q(384,25)
    lo=16*H[1,0]+96*I
    print(bits,n,d,len(ix),'gap',gap,'lo',lo.str(56),'hi',(lo+gap).str(56))
    assert gap>0 and gap<arb('1.748e-48')
    assert lo>arb('-0.0526293269847778725488752938077275736496') and lo+gap<arb('-0.05262932698477787254887529380772757364955')
if __name__=='__main__':
    for bits in (512,256):run(bits,40,21)
