if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from geometry import *
def times(a,b):
    x,y=a;z,w=b
    return (x*z-y*w,x*w+y*z)
def diff(z):
    x,y=z
    return ((D(x,2)-D(y,3))*half,(D(y,2)+D(x,3))*half)
def spin(z,n):
    return tuple(x-n*y for x,y in zip(diff(z),times(t,z)))
def scale(z,k):return tuple(x*k for x in z)
def norm(z):return z[0]**2+z[1]**2
def refl(z):
    a,b=z
    return [[a,b],[b,-a]]
def check(A,B,title):
    for i,j in product(range(2),repeat=2):
        residual=A[i][j]-B[i][j]
        assert not residual,(title,i,j,len(residual),list(residual.items())[:3])
    print("identity",title,"PASS")
def get(rows,p):
    return mat(lambda i,j:entry(rows,i,j,p),range(2))
a,b=t
fx,fy=f(0,1),f(0,0,1)
rawF=(-f(0,0,2)-a*fx+b*fy-L*s*s*f(), f(0,1,1)-a*fy-b*fx)
assert D(rawF[0],2)==-D(rawF[1],3) and D(rawF[1],2)==D(rawF[0],3)
psi=scale(rawF,q**-3*s**-2)
Jpsi=(-psi[1],psi[0])
for z,U in zip(F,[psi,Jpsi]):
    assert z*2==sum(w*pv(jet(i),2) for i,w in zip(physical,U))
Q4=mat(lambda i,j:16*q*q*(c4[0]*psi[i]*psi[j]+c4[1]*Jpsi[i]*Jpsi[j]+c4[2]*half*(psi[i]*Jpsi[j]+psi[j]*Jpsi[i])),range(2))
check(get(algebraic,3),Q4,"C4 including mixed")
Y4=spin(spin(rawF,2),3)
g=(ca,cb)
V=refl(scale(times(g,Y4),-12*q**-1*s**-4))
check(get(V1,1),V,"linear cubic")
grad=(qq(0,1),qq(0,2))
U=times(scale((grad[0],-grad[1]),q**-1*s**-1),psi)
d=tuple(x-y*half for x,y in zip(scale(spin(rawF,2),q**-3*s**-3),times(scale(grad,q**-1*s**-1),psi)))
isotropic=(norm(d)+norm(U)*Q(1,4))*norm(g)
anisotropy=refl(times(times(g,g),times(d,U)))
T2=mat(lambda i,j:-72*q*q*(isotropic*(i==j)-anisotropy[i][j]),range(2))
if plain:
    for i in physical:
        target=sum(T2[i-4][j-4]*pv(jet(j),3) for j in physical)
        correction=P()
        for w,k,l in zip([ca*ca,cb*cb,2*ca*cb],"ijk","lmn"):
            correction+=w*(coefficient(V5[i],"_"+l)+4*L*coefficient(algebraic[i],"_"+k))
        assert V2[i]-target==correction*Q(-3,8),"plain vs tuned"
    print("plain minus tuned: -3/8 (box+4L) for both parities PASS")
else:
    check(get(V2,3),T2,"quadratic cubic")
report("Both parities, full matrices and holomorphic transport PASS")
