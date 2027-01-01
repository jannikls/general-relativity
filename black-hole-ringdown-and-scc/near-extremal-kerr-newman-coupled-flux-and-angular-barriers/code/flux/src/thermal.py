"""Finite matrices in the unit-flux basis. The ODE series are recentered."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from loc import solve_all, acb_mat, arb, ctx, gam
import sys
ctx.threads=1
def adj(A):return A.transpose().conjugate()
def frob(A):return sum(abs(z)**2 for z in A.entries()).sqrt()
def hermitian_upper(A):return max(sum(abs(A[i,j]) for j in range(A.ncols())) for i in range(A.nrows()))
def report(d,al,m,s,L):
    h=solve_all(d,al,m,s,L)
    p,q,w=h['p'],h['q'],h['w']
    assert p>0 and q>0
    z=(-h['Zz']).exp()
    b=z*(-4*arb.pi()*arb(d)*arb(s)).exp()
    c=(1/h['lam2']).sqrt()
    k=q/p
    n=h['nc']
    I=acb_mat(n,n)
    for i in range(n):I[i,i]=1
    def flux_basis(T,t):
        return acb_mat(n,n,[T[i,j]*(t*h['W'][i]/h['W'][j]).sqrt() for i in range(n) for j in range(n)])
    D=flux_basis(h['Dm'],h['fm']/h['fp'])
    V=flux_basis(h['Um'],h['fm']/h['fp'])
    U=V/c
    T=flux_basis(h['Ji'],q*h['fp']*h['ifi']/w)
    Y=T*adj(T)
    tau=hermitian_upper(Y)
    assert tau<1
    eta=b/(1-tau).sqrt()
    emax=(c*eta+(c*c*eta**2+(1-eta**2)*(c*c-k)).sqrt())/(1-eta**2)
    diff=frob(D-V)
    defect=frob(U*adj(U)-I)
    # Proxy assumes the interior conservation law. The truncated matrix need not be PSD.
    R=D*adj(D)-k*I
    E2=hermitian_upper(R)
    # Alternative using R R^dagger = I-T T^dagger and the continuation relation.
    true_proxy=(D-V)*(I-Y)*adj(D-V)/(b*b)
    e2=hermitian_upper(true_proxy)
    gap=hermitian_upper(R-true_proxy)
    peak=max(abs(u) for u in (D-V).entries())
    cov=2*(D*Y*adj(D)-k/(1-z*z)*(U*Y*adj(U)))
    gd,gu=gam(h,None)
    f=lambda x: x.str(9,radius=False) if isinstance(x,arb) else str(x)
    vals=[ctx.prec,d,al,m,s,L,z*z,tau,eta,diff,defect,peak,E2,e2,gap,emax**2,hermitian_upper(cov)/(k*tau*z*z),gd,gu]
    print(' '.join(map(f,vals)),flush=True)
if __name__=='__main__':
    print("bits d alpha m sigma L exp(-2Z) tauUpper etaUpper ||D-cU||F unitarityDefect max_entry naive_E2_Rowsum continuation_E2_Rowsum defect_Rowsum bound_squared normalized_cov_upper GD GU",flush=True)
    for args in [('.05','.95',1,'8',3),('.05','.95',1,'4',3),('.05','.95',1,'2',3),('.05','0',1,'4',3)]:
        report(*args)
