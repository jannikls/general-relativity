"""Spectral witnesses for the angular Dirac block. Run with python -B."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import sys, socket, platform, time, resource
import numpy as np
import flint
from flint import arb as R, arb_mat as Mat, ctx
ctx.threads = 1

points = [(10,10),(10,50),(10,90),(30,30),(30,80),(30,95),(50,50),
          (50,80),(70,70),(70,20),(90,40),(90,5),(99,10),(99.5,5)]
ratios = [-300,-150,-50,-5,1,10,25,50,75,90,99,100,125,200,400]

def setup(bits):
    ctx.prec = int(bits)
    assert ctx.prec in (256,512)
    print(platform.system(),platform.machine(),sys.version.split()[0],
          "python-flint",flint.__version__,"FLINT",flint.__FLINT_VERSION__,
          "numpy", np.__version__, "bits",ctx.prec,"threads",ctx.threads,flush=True)

def constants(Q,L,z,m,w):
    q = Q*Q
    D = 1-q
    T = 4*q*z*(z-D*m)/D**2
    K = L**2-T
    c = 3/(2*Q)
    N = ((L-c)**2*(K-c*c+2)**2 - T*K**2
        + K*(2*(7+8*q*D)*z**2-14*D*m*z)/D**2
        + 4*L*((2*q-3)*(2*q-1)*z**2+(4*q-3)*D*m*z)/(Q*D**2)
        + 3*((16*q**2+16*q-39)*z**2+(39-32*q)*D*m*z)/(4*q*D**2))
    return K,N,N/8+2*q*w**2

def angular(Q,z,m,n):
    # Interleave the two spin components in increasing degree. Keep both
    # exterior rows, even though trial vectors vanish there.
    low = abs(m)
    basis = [(j,s) for j in range(low,low+n+1) for s in (1,2) if j>=s]
    size = len(basis)-2
    ix = {v:i for i,v in enumerate(basis)}
    A = Mat(size+2,size)
    q = Q**2
    t, b, C = (1+q)/(1-q), 2*Q/(1-q), 3/(2*Q)
    k = lambda j: R((j-1)*(j+2)).sqrt()
    def cosine(i,j,s):
        if min(i,j)<s: return R(0)
        if i==j: return R(-m*s)/(j*(j+1))
        l = max(i,j)
        return (R((l*l-m*m)*(l*l-s*s))/(4*l*l-1)).sqrt()/l
    for j,(l,s) in enumerate(basis[:size]):
        for p in (l-1,l,l+1):
            if (p,s) in ix:
                A[ix[p,s],j] = (2*s-3)*(z*b*cosine(p,l,s)+(C if p==l else 0))
            if (p,3-s) in ix:
                v,u = (p,l) if s==1 else (l,p)
                sine = k(v)*cosine(v,u,1)-k(u)*cosine(v,u,2)
                A[ix[p,3-s],j] = z*t*sine - (k(l) if p==l else 0)
    return A

def witnesses(Q,z,m,n=26,count=3):
    A = angular(Q,z,m,n)
    size = A.ncols()
    B = Mat([[A[i,j].mid() for j in range(size)] for i in range(size)])
    assert all((A[i,j]-A[j,i]).contains(0) for i in range(size) for j in range(max(0,i-3),i))
    w,U = np.linalg.eigh(np.array(B.tolist(),dtype=float))
    out = []
    for sign in [1,-1]:
        ids = sorted(np.flatnonzero(sign*w>0),key=lambda j: abs(w[j]))[:count]
        for j in ids:
            x = Mat([[R(float(a))] for a in U[:,j]])
            mu = R(float(w[j]))
            for _ in range(2):
                S = Mat(B)
                for i in range(size): S[i,i] -= mu
                y = S.solve(x,algorithm="approx")
                scale = (y.transpose()*y)[0,0].sqrt().mid()
                assert scale > 0 and scale.is_finite()
                x = Mat([[(y[i,0]/scale).mid()] for i in range(size)])
                mu = ((x.transpose()*(B*x))[0,0]/(x.transpose()*x)[0,0]).mid()
            # Only this step has to be rigorous. Include the two tail rows.
            res = A*x
            for i in range(size): res[i,0] -= mu*x[i,0]
            sq = sum(res[i,0].abs_upper()**2 for i in range(size+2))
            rad = (sq/(x.transpose()*x)[0,0]).sqrt().upper()
            lam = R(mu,rad)
            assert sign*lam>0 and lam.rad()<R("1.2e-19")
            assert all(not lam.overlaps(v) for v in out)
            out.append(lam)
    assert len(out)==2*count
    return out

def scan(path):
    t = time.monotonic()
    lowK, lowRatio, maxrad = 100,100,0
    cases = sup = negK = threshold = 0
    with open(path,"x") as f:
        print("100a 100Q m pct slot lambda K N c barrier_depth",file=f)
        for ap,qp in points:
            a,Q = R(ap)/100,R(qp)/100
            kappa = 1-a*a-Q*Q
            assert kappa>0
            s = kappa.sqrt()
            rp = 1+s
            for m in (1,2,-1,-2):
                for pct in ratios:
                    w = pct*a*m/(100*(rp*rp+a*a))
                    z = a*w
                    for j,L in enumerate(witnesses(Q,z,m)):
                        K,N,c = constants(Q,L,z,m,w)
                        assert N>0 and c>0 and (K>0 or K<0)
                        negK += int(K<0)
                        cases += 1
                        depth = R(0)
                        maxrad = max(maxrad,float(L.rad()))
                        v = w*(rp*rp+a*a)-a*m
                        if pct==100:
                            assert v.contains(0) and -2*s*K<0
                            threshold += 1
                        if 0<pct<100:
                            sup += 1
                            re = (a*m/w-a*a).sqrt()
                            delta = (re-rp)*(re-1+s)
                            V = w*(re**2+a*a)-a*m
                            depth = K*delta-V**2
                            assert w*v<0 and re>rp and delta>0 and K>0 and depth>0
                            assert V.contains(0) and w*((re-1)*V-2*re*w*delta)<0
                            lowK = min(lowK,float(K.lower()))
                            lowRatio = min(lowRatio,float((K/(m-z)**2).lower()))
                        print(ap,qp,m,pct,j,*[v.str(28).replace(' ','') for v in (L,K,N,c,depth)],file=f)
            print("point",ap,qp,"checked",cases,"barriers",sup,flush=True)
    print("N,c positive",cases,"K negative",negK,"strict barriers",sup,
          "thresholds",threshold,"max radius",maxrad,"min K, ratio (rounded)",lowK,lowRatio)
    assert (cases,sup,threshold,negK)==(5040,2352,336,20)
    print("PASS elapsed_s",round(time.monotonic()-t,2),"ru_maxrss_native",resource.getrusage(0).ru_maxrss)
if __name__=="__main__":
    setup(sys.argv[1])
    scan(sys.argv[2])
