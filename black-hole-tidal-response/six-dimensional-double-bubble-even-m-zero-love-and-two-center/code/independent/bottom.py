"""Re-derive both sectoral columns. Scale the ends by h and differentiate at h=0."""
from field4 import *
from math import factorial
if not __debug__:raise SystemExit(2)
t,s,n,L,h=variables('t','s','n','L','h')
D=t-s
def at(r,u,v,w=0):
    def sub(y):return y.compose(R(u).a,R(v).a,n.a,L.a,R(w).a)
    return R(sub(r.a),sub(r.b))
def order(f,k):
    for _ in range(k):f=f.diff(4)
    return at(f,t,s)/factorial(k)
def der(f,i):
    return f.diff(i)+f*((3*n-1)/[t,s][i]-(1-2*i)*(4*n+1)/D)
W=-(4*n*n+2*n-3)/(2*(2*n+1)*(4*n+1))
first=[R(),R()]
second=[R(),R()]
for i,(x,y,z) in enumerate([(L*h,R(),-h),(-h,L*h,R()),(R(),-h,L*h)]):
    def S(r):return (r-x)*(r-z)
    def T(r):return (r-y)*S(r)
    def single(f,j):
        r=[t,s][j]; w=der(f,j)
        return T(r)*der(w,j)+(T(r).diff(j)+(r-y)*S(r).diff(j))*w+(4-n*n)*r*f
    def err(f,k):return order(single(f,0)-single(f,1),k)
    f=R(1)
    for k,basis in [(1,[1/t+1/s]),(2,[1/t**2+1/s**2,1/(t*s)])]:
        b=err(f,k)
        a=[err(w,0) for w in basis]
        # solve two scalar equations at convenient angles, verify the functional identity
        if k==1:cf=[-at(b,2,1)/at(a[0],2,1)]
        else:
            c,d,e=[at(w,2,1) for w in a+[b]]
            j,l,r=[at(w,3,1) for w in a+[b]]
            cf=[(r*d-l*e)/(c*l-j*d),(j*e-r*c)/(c*l-j*d)]
        f+=h**k*sum(u*v for u,v in zip(cf,basis))
        assert not err(f,k)
    def image(p):
        r=T(t)*S(s)*der(p,0)-T(s)*S(t)*der(p,1)
        w1=r-D/2*(s*t*(2*x-y-z)-(s+t)*(x*y+x*z-2*y*z))*p
        w2=r+D/2*(s*t*(x+y-2*z)-(s+t)*(2*x*y-x*z-y*z))*p
        a=[w1,w2,-w1-w2]
        return a[-i],a[1-i]
    jump=single(f,0)/((4*n+1)*(2*n+1))
    for j,(A,B) in enumerate(zip(image(f),image(jump))):
        first[j]+=A
        second[j]+=B-h*[W,(L+1)*W,0][i]*A
def lead(f,k):
    assert all(not order(f,l) for l in range(k))
    p=order(f,k)/(t*s*D)
    assert not p.diff(0) and not p.diff(1)
    return p
a,b=[lead(v,1) for v in first]
c,d=[lead(v,2) for v in second]
det=a*d-b*c
assert not det-3*L*(L+1)*(n-1)*(2*n-1)**2/(4*(4*n+1))
for z in [a,b,c,d,det]:
    v=z.b.leading_coefficient()
    print(z.a/v,'over',z.b/v)
print('order cancellations and symbolic determinant passed')
