"""Exact numerator construction and independent Arb jets in physical coordinates."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable Python optimization (-O, -OO or PYTHONOPTIMIZE).")

import sys
from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat, arb, arb_series, ctx
ctx.prec=int(sys.argv[1]);ctx.cap=3;ctx.threads=1
print('bits',ctx.prec)
x,y=fmpq_mpoly_ctx.get(['x','y']).gens()
D=x-y
def numerator(a,b,c,n,ell):
    P=(y-a)*(y-b)*(y-c)
    dp=P.derivative(1)
    def col(j):
        t=y**j
        return ((P*t.derivative(1)).derivative(1)+(1-n*n)*y*t).to_dict()
    cols=[col(j) for j in range(n)]
    assert all(int(j)<n for v in cols for i,j in v)
    M=fmpq_mat([[v.get((0,i),Q(0)) for v in cols] for i in range(n)])
    pol=(M.charpoly()**2).coeffs()[::-1]+[Q(0)]*(ell-2*n)
    # numerator of F after k Horner steps, common denominator D^(2k+1)
    T=y**0
    for k,h in enumerate(pol[1:]):
        p=2*k+1
        L=D*T.derivative(1)+p*T
        T=P*(D*L.derivative(1)+(p+1)*L)+dp*D*L+(1-n*n)*y*D**2*T+h*D**(p+1)
    assert T==T.compose(y,x) and max(T.degrees())<=2*ell-n
    assert T.compose(y,y)==P**ell*__import__('math').factorial(2*ell)
    return [(int(i),int(j),arb(z)) for (i,j),z in T.to_dict().items()]
def sample(E,r,z,ell,T):
    a,b,c=E
    A,B,C=[(r*r+(z-u)**2).sqrt() for u in E]
    k=((c-b)*A-(c-a)*B+(b-a)*C)/(2*(c-b)*(c-a)*(b-a))
    S=(A-B)/(a-b)+2*c*k
    # (x/D,y/D,1/D) are affine in distances. No divisions by small k.
    X=[arb_series([1])]; Y=X.copy(); H=X.copy(); Z=X.copy()
    for _ in range(2*ell):
        X.append(X[-1]*(S+1)/2);Y.append(Y[-1]*(S-1)/2);H.append(H[-1]*k)
        Z.append(Z[-1]*((b*c-a*(b+c))*k+a*S-A))
    return sum(v*X[i-l]*Y[j-l]*Z[l]*H[2*ell-i-j+l] for i,j,v in T for l in [min(i,j)])
def tests():
    count=0
    for rods in [(-1,0,1),(-1,Q(3,7),1),(-2,Q(-1,2),1),(0,Q(1,9),1)]:
        E=list(map(arb,rods))
        worst=arb(0)
        for n in range(1,6):
            for ell in range(2*n,2*n+4):
                T=numerator(*rods,n,ell)
                assert min(2*ell-max(i,j) for i,j,_ in T)>=0
                for rr,zz in [(Q(4,5),Q(1,4)),(Q(2,7),Q(-4,9)),(Q(5,3),Q(4,3))]:
                    r,z=arb(rr),arb(zz)
                    R=[(r*r+(z-e)**2).sqrt() for e in E]
                    W=1/(r*r)
                    for i,j in ((0,1),(0,2),(1,2)):
                        W*=((1+(r*r+(z-E[i])*(z-E[j]))/(R[i]*R[j]))/2).sqrt()
                    f=sample(E,arb_series([r,1]),arb_series([z]),ell,T)
                    g=sample(E,arb_series([r]),arb_series([z,1]),ell,T)
                    assert (f[0]-g[0]).contains(0) and not f[0].contains(0)
                    res=(2*f[2]+2*g[2]+f[1]/r)/(4*n*n*W*f[0])-1
                    assert res.contains(0) and res.abs_upper()<arb(2)**(135-ctx.prec)
                    worst=max(worst,res.abs_upper());count+=1
        print('rods',rods,'60 relative residual balls, maximum upper endpoint',worst.str(8))
    print('jets',count)
def axis():
    total=0
    for N in [1,2,3,7,23]:
        for e in [arb(-3)/5,arb(7)/2]:
            # chi=e(z²-rho²/2) supported over [-1,1]
            for k in range(N):
                z=arb(2*k+1)/N-1
                def boundary(t):
                    return -(z+t)*abs(z-t)/2
                shift=-e*z*z+e*(boundary(1)-boundary(-1))
                assert (shift+e).contains(0) and (shift+e).abs_upper()<arb(2)**(12-ctx.prec)
                assert (shift.exp()*e.exp()).contains(1)
                total+=1
    print('finite tide period tests',total)
def pair():
    for q in [Q(1001,1000),Q(101,100),Q(103,100),Q(11,10),Q(2)]:
        t=arb(q); I=(1+3*t*t)**3/27; a=-(3*t*t-9*t+4)/(2*(1+3*t*t)); M=9*t/(1+3*t*t)
        b=M-a; u=a*b/M; J=(3*t**6+30*t**4+3*t*t-4)/6
        theta=t*(t*t-1); d=4/theta; g=arb(4); s=I.sqrt().sqrt()
        mid=-(d/M)**4/16; cm=-(u/(4*M))*(d/M)**4
        K=8*u**3*d**6*I/(g*g*M**5); c=J/(I*u*d)
        G=u*s+J/(s**3*d)
        spring=g*g/(4*G*(d*s)**4)
        delta=-(u*s)*(d*s)/spring
        test=-(2*u*s*d*s*delta)/(M*s)**5-K*(1+c)
        assert test.contains(0) and test.abs_upper()<arb(2)**(90-ctx.prec)
        assert K>0 and G>0 and cm<0
        assert (cm/mid-4*u/M).contains(0)
        if q==2: assert (cm/mid-arb(17)/81).contains(0)
        B=sum(((m*s)**2+(theta/(2*s))**2).sqrt() for m in (a,b))-M*s
        ratio=B/((theta/s)**2/(8*u*s))
        assert (4*u**3*d**6/(g*g)*(b-a)**2*u*d**4/(4*M*M)-(u*u*d**5*(b-a)/(M*g))**2).contains(0)
        assert (u*d**2*(u*d**2/(g/2))-2*u**2*d**4/g).contains(0)
        print('t',q,'d/M,formal LO,factor,mid,cm,ratio,binding',*(v.str(18) for v in (d/M,K,1+c,mid,cm,cm/mid,ratio)))
    assert (arb(61)/16/(arb(9)/8)+arb(9)/2-arb(71)/9).contains(0)
tests();axis();pair();print('PASS')

