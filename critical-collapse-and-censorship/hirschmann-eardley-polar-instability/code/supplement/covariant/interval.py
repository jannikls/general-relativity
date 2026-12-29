"""Finite spectral system only. Each solve encloses all Newton corrections."""
from refine import *
ctx.prec=260
def certify(n,c=9):
    data=grid(n,c,True)
    p=[arb(l.strip()).mid() for l in open(f'fixed{n}_{c}.dat')]
    J=bg_matrix(data,[v+arb(0,'1e-42') for v in p],True)[0]
    R=bg_matrix(data,p,True,False)[1]
    d=J.solve(R,algorithm="precond").entries()
    assert all(abs(q)<arb('1e-42') for q in d)
    print("BG strict inclusion",max(float(abs(q)) for q in d),flush=True)
    box=[v-q for v,q in zip(p,d)]
    par=params(n,c,True,box)
    s,*v=[acb(*[arb(t).mid() for t in l.split()]) for l in open(f'mode2_{n}_{c}_0.dat')]
    idx=0; v=[(u/v[0]).mid() for u in v]; v[0]=acb(1)
    assert v[idx]==1
    R=acb_mat(5*n,1,act(par,s,2,jet(par,v)))
    r=arb('1e-32')
    noise=acb(arb(0,r),arb(0,r))
    T=s+noise
    mat=matrix(par,T,2,True)
    jets=jet(par,[u+noise if i!=idx else u for i,u in enumerate(v)])
    dp=act(par,T+1,2,jets);dm=act(par,T-1,2,jets)
    for i in range(len(v)):mat[i,idx]=(dp[i]-dm[i])/2
    print('solving',n,flush=True)
    a=mat.solve(R,algorithm='precond').entries()
    print('largest correction',max(float(abs(u)) for u in a),'s enclosure',s-a[idx],flush=True)
    assert all(abs(u)<r for u in a)
    H=v[0];J=v[n]-a[n];Z=1/box[2*n+1]
    print('PASS strict inclusion finite problem',n,'Weyl',abs(3*(H+J)/(4*Z**2)),abs(3*(H-J)/(4*Z**2)))
if __name__=='__main__':certify(int(sys.argv[1]))
