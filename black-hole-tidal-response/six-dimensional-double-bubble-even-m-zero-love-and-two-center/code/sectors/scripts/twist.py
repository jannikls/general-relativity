"""Independent Green bounds for the nonzero in-plane residue at m=1.
Use magnetic and electric dipoles and an electric quadrupole test function."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from magnetic import *
ctx.prec=256
def compute(E):
    W=u*v*(1+u)*(1-v) if E else u*v*(1-u*u)*(1-v*v)
    V=Q(15 if E else 25,4)
    def op(N,k):
        if not E:return act(N,k)
        out=0
        for x,y,eps in [(u,'u',1),(v,'v',-1)]:
            p=N.derivative(y)
            out+=x*(1-x*x)*(S*S*p.derivative(y)-2*k*S*p+k*(k+1)*N)
            out+=(2+eps*x-5*x*x)*S*(S*p-k*N)-V*x*S*S*N
        return out
    def singular(k,dmax):
        P=R.constant(1) if k==3 else u-v
        for d in range(1 if k==3 else 2,dmax+1):
            if k==5 and d==2:
                P-=Q(1,2)*(u-v)**2
                assert not any(sum(ij)==d+1 for ij,c in op(P,k).terms())
                continue
            L=[u**(d-j)*v**j+(-1)**d*v**(d-j)*u**j if 2*j!=d else (u*v)**j for j in range(1+d//2)]
            cols=[op(p,k) for p in L+[-P]]
            M,r=fmpq_mat([[p[i,d+1-i] for p in cols] for i in range(d+2)]).rref()
            assert r==len(L) and all(M[i,i] for i in range(r))
            P+=sum(M[i,r]*p for i,p in enumerate(L))
        assert all(sum(ij)>=dmax+2 for ij,c in op(P,k).terms())
        return P
    T=singular(3,10)
    Z=op(T,3)
    # Choose any correction. Normal equations use the energy bilinear form.
    n=10
    base=[u**i*v**j for i in range(n+1) for j in range(n+1-i)]
    C=[op(p,0)/S**2 for p in base]
    M=arb_mat([[-integ(W*p*q,0) for q in C] for p in base])
    h=M.mid().solve(arb_mat([[integ(W*p*Z,5)] for p in base]).mid(),algorithm='approx').mid()
    H=sum(h[i,0].fmpq()*p for i,p in enumerate(base))
    H-=S*((H[1,0]+H[0,1])/2)
    P=T+S**3*H
    Z=op(P,3)
    B=integ(W*Z**2,11)/V
    assert B>0
    K=A(H[0,0])+2*integ(W*P*Z,8)+A(0,2*B)
    print('electric' if E else 'magnetic','K11',K,'energy <=',B)
    if not E:return K
    # e has constant e0 and linear e1 (u-v) plus a symmetric linear term if the residual is constant.
    # Integrate W*(e L T2 - T2 L e). Only e1+e0/2 survives.
    U=singular(5,6)
    B2=integ(W*op(U,5)**2,15)/V
    assert B2>0
    J=A((H[1,0]-H[0,1]+H[0,0])/2)+6*integ(W*U*Z,10)+A(0,6*(B*B2).sqrt())
    print('mixed raw',J,'K12 normalized',J/A(5).sqrt(),'test residual bound',B2)
    return K,J
B=compute(False)
E,L=compute(True)
res=3*B/2-6*E+3*L
print('dipole coefficient in sum (uv)^1/2 S',res,'residue in unnormalized 1- to 1- channel',res/3)
assert res>A('0.820') and res<A('0.822')
