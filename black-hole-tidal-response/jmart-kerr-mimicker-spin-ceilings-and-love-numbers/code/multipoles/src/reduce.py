"""Exact removal of the ambipolar poles and reduction to three affine coefficients.
Remote only. All divisions of polynomials below are exact in the indicated ring.
"""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq_mpoly_ctx
import json

def running():
    x,y,q,s=fmpq_mpoly_ctx.get(("x","y","q","s")).gens()
    red=lambda a:a%(s*s-3)
    def divide(a,b):
        z,r=divmod(red(a),b)
        assert red(r)==0 and red(z*b-a)==0, (b,r)
        return red(z)
    # N=2 sqrt(3), m=3, c=1, alpha=2; q measured in these same units
    N=2*s; r=x+4; u=r-N-2*y; v=r+N+2*y; d=N-3; i=(N+3)/3
    assert red(d*i)==1
    D=x*(x+2)+4*(1-y*y)
    g=red(-3*q*i/2+q**3*i**3*(2-(N+3)/4)/4)
    h=red(1-g*g)
    A=red((u+q*q*i)*v)        # Z Xi
    B=red(g*(v-2*N)*u**2-3*q*r*u+q**3*i*i*((-d-4*y)*u-2*d*v)/2) # u Xi mu
    C=red(2*(g*u-q**3*i**2))  # u nu/sin²
    W=divide(C*D-2*B,u)
    I=divide((u+q*q*i)**3*v*D-B*B,u**2)
    j=divide(W,x)
    assert red(j+q**3*(N+3)*i**2/4)==0
    U=divide(I+j*j*x*x/4,D)-h*D
    assert U.degrees()[0:2]==(1,1) and U.derivative(0).derivative(1)==0
    b=U.derivative(0); Y=U.derivative(1); L=U.subs({0:0,1:0})
    assert red(b-(6+3*q*q*i+6*g*q+4*g*g*d))==0
    assert red(Y+2*((-3*q*q+2*N*d)*i-2*g*q**3*i*i))==0
    T=red((x+2)*(h*D+U)-j*j*x/4)
    assert red(D*T-((x+2)*I-j*j*x*(1-y*y)))==0
    # In the coframe E = d tau + Ptheta d phi, d phi the three spatial coefficients
    # have denominators (u+q²/d)² v² only. Factors of sin² stripped as appropriate.
    off=v*divide(2*(u+q*q*i)**3*v-B*C,u)
    pp=v**2*red((u+q*q*i)**3*v-(1-y*y)*C*C)
    # Gram matrix and g_t vanish on the shrinking vector at x=0.
    X0=red(u*v).subs({0:0})
    for f in [-X0*I+2*(1-y*y)*off,-X0*off+2*pp,-X0*B+2*(1-y*y)*C*u*v]:
        assert red(f.subs({0:0}))==0, f.subs({0:0})
    # potential A = -(dt+k)/Z - q/u E - q y dphi
    divide(B+q*(u+q*q*i)*v,u)
    # At the bolt the magnetic contraction equals q(v-2y), constant there.
    print("RKTB: ambipolar poles removed; kernel, time factor and charges OK")
    print("g h j b Y L",g,h,j,b,Y,L)
    data={name:[[int(k[2]),int(k[3]),str(value)] for k,value in z.to_dict().items()]
          for name,z in zip(["g","h","j","b","Y","L"],[g,h,j,b,Y,L])}
    with open("running.json","w") as file:json.dump(data,file,sort_keys=True,indent=1)

if __name__=="__main__":running()

def dyonic():
    # r+=1, r-=-z, x=r-1, n^2=a^2-z, Q=q^2
    x,y,Q,z,a,n=fmpq_mpoly_ctx.get(("x","y","Q","z","a","n")).gens()
    red=lambda t:t%(n*n-a*a+z)
    b=1+z; s=1-z; R=n*(x+b/2)-a*s*y/2; E=b*b-4*a*a
    D=x*(x+b)+a*a*(1-y*y)
    P=(1-Q**3*z)**2; m=1-Q**3*z*z; W=(1+Q**3*z)**2-4*Q**3*a*a
    f=1-Q**2*z*z; g=1-Q**4*z*z
    B=s*f*P+4*Q**2*n*n*(-2*(1-Q)*z*(1-Q**3*z)-s*g)
    F=Q*(B*R+E/2*((a*f*y-n*(2-f))*P+4*Q**2*n*n*(n*(2-g)-a*g*y)))
    # Extra digit of 1-Q clears Z, which contains (1+Q²)/(1-Q²).
    Z=(1-Q**2)*W*m*(s*R+E*a*y/2)+W*m*E*(1+Q**2)*n/2
    G=2*(1-Q**2)*m*R+Q**2*E*(n*(1+Q*z)-a*(1-Q*z)*y)
    T=red(F*Z-n*n*m*Q*W*G**2+n*n*m*P*Q**3*E**2*W*x*x)
    rem=T*a**2+D*T.derivative(1).derivative(1)/2
    assert red(rem)==0
    print("HPS: (F1-D)(Z-D)-F2² + (2J/a)² x² = constant * D identically for all a,q,z")
if __name__=="__main__":dyonic()
