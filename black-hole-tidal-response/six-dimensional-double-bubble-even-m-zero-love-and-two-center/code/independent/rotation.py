"""Bound the rotation numerator by an independent residual projection."""
if not __debug__: raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from galerkin import *
ctx.prec=300
def estimate(is_electric):
    weight=(u+u*u)*(v-v*v) if is_electric else W
    mass=Q(15 if is_electric else 25,4)
    def div(P,k):
        z=-mass*weight*P*S**3
        for i,y in enumerate(A):
            flux=weight*y*(S*P.derivative(i)-k*P)
            z+=flux.derivative(i)*S-(k+1)*flux
        return z/weight
    def singular_tide(k):
        start=R.constant(1) if k==3 else (u-v)-(u-v)**2*Q(1,2)
        basis=[]
        for j in range(1 if k==3 else 3,9):
            for i in range(j//2+1):
                basis.append(u**i*v**(j-i)+(-1)**j*v**i*u**(j-i))
        ops=[div(p,k) for p in basis+[-start]]
        A0,r=fmpq_mat([[z[i,j-i] for z in ops] for j in range(10) for i in range(j+1)]).rref()
        assert r==len(basis)
        result=start+sum(A0[i,r]*p for i,p in enumerate(basis))
        assert min(sum(idx) for idx,x in div(result,k).terms())>=10
        return result
    T=singular_tide(3)
    z=div(T,3)
    basis=[R.constant(1),u-v]+[u**j*v**(i-j) for i in range(2,9) for j in range(i+1)]
    ops=[div(p,0)/S**2 for p in basis]
    mat=arb_mat([[integral(weight*f*g,1) for f in ops] for g in ops])
    rhs=arb_mat([[-integral(weight*f*z,6)] for f in ops])
    a=mat.solve(rhs).mid()
    H=sum(a[i,0].fmpq()*p for i,p in enumerate(basis))
    P=T+S**3*H
    Z=div(P,3)
    b=integral(weight*Z**2,11)/mass
    assert b>0
    k=H[0,0]+2*integral(weight*P*Z,8)
    K=k.union(k+2*b)
    print('electric' if is_electric else 'magnetic','K',K,'error energy',b.str(6))
    if not is_electric:return K
    U=singular_tide(5)
    bq=integral(weight*div(U,5)**2,15)/mass
    I=H[1,0]+H[0,0]/2+6*integral(weight*U*Z,10)
    mixed=I+arb(0,(6*(b*bq).sqrt()).abs_upper())
    print('mixed',mixed)
    return K,mixed
B=estimate(False)
E,L=estimate(True)
res=3*B/2-6*E+3*L
print('rotation numerator',res,'residue',res/3)
assert res>arb('0.820') and res<arb('0.822')
