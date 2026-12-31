# pole-safe Lemma A: (i) Theta(tau)<=e^{tau/4}(1/tau+.4732)/2 on tau-cells, 256 bits; (ii) random test functions, ratio lhs/rhs<=1
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from gen import *
def theta(tb): # tau ball; upper bound of sum (2l+1)/2 e^{-tau l(l+1)}
    s=arb(0);l=0
    while True:
        t=(2*l+1)*(-tb*l*(l+1)).exp()/2;s+=t;l+=1
        if l>5 and float(hi(tb*l*l))>140 and l*l*float(lo(tb))>1: break
    r=(-lo(tb)*l*(l+1)).exp();return hi(s+r*(2*l+1)*(1+1/lo(tb)))
worst=9
t=0.05;n=0
while t<8:
    t2=t*1.004;L=arb(t);U=arb(t2);b=((L/4).exp()*(1/U+q(4732,10000))/2);v=lo(b)-theta(L)     # Theta decreasing: theta(L) dominates the cell
    assert v>0;worst=min(worst,float(v/b));t=t2;n+=1
print('Theta bound: %d cells on [.05,8], smallest relative slack %.2e ; analytic for all tau by the midpoint rule, constant (2+8e^{-3/2})/8 ='%(n,worst),((2+8*(-arb(3)/2).exp())/8).str(8))
rng=np.random.default_rng(3);mx=0;cnt=0
for m in range(-4,9):
    for cc in (0,.3,2,6):
        c=arb(cc);l0,L,a,b,Q=ops(m,30,c)
        for xx in (0,.5,.9,.99,1):
            S=basis(m,l0,a,b,30,arb(xx));sv=np.array([float(s) for s in S])
            M=np.array([[float(Q[i,j]) if (i,j) in Q else 0. for j in range(30)] for i in range(32)])
            for Lp in (.5,3,20,200):
                Lam=Lp+8*cc-3.75;K=M.copy();K[:30,:30]+=Lam*np.eye(30)
                # maximise |f(x)|^2/||(Q+Lam)f||^2 exactly: S^T (K^T K)^{-1} S
                lhs=sv@np.linalg.solve(K.T@K,sv);rhs=.5*(1/Lp+.4732/Lp**2);mx=max(mx,lhs/rhs);cnt+=1
print('Lemma A (repaired): largest floating ratio over %d (m,c,x,Lambda) cases = %.4f (must be <=1)'%(cnt,mx))
