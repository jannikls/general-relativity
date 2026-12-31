"""Independent uniform-star check by Gauss series and a positive integral."""
from flint import arb as B, arb_poly as Poly, ctx
from pathlib import Path
__author__ = "Jannik Schilling"

def check():
    ctx.prec=300
    alpha=(B(33).sqrt()-1)/4
    x=B(2)/3
    q=2-x
    a=B(1)
    w,d=[],[]
    for n in range(160):
        w.append(a)
        d.append((alpha+n)*a)
        a*=x/2*(n+alpha)*(n+alpha+3)/((n+1)*(n+2*alpha+B(3)/2))
    # For n >= 160 both coefficient ratios are bounded by
    # (n+3)(n+5)/(3(n+1)n) < 1/2. Enclose both tails by a
    # constant error in the integrand for all 0 <= t <= 1.
    err=B(0,2*(alpha+160)*a)
    W=Poly(w)+Poly([err])
    D=Poly(d)+Poly([err])
    Q=Poly([2,-x])
    integrand=((Q*Q+Q-1)*D*D*4+(Q+1)*W*W*16)*(B(1)/3)
    integral=sum(v/(2*alpha+1+n) for n,v in enumerate(integrand.coeffs()))
    # S/(R^2 x^(2 alpha)) at the surface
    S=q*integral/x**2
    c=B(4)/9
    L=-2*q
    wr=W(B(1))
    dr=q/(1-x)*D(B(1))
    inertia=dr/((6*wr+2*dr)*c**3)
    z=1/c-1
    g=z*z-1
    log=2*B(3).log()
    H=3*g*log/2-3*z+2*z/g
    V=6+2/g-3*z*log
    quad=1+8*c**4*(36*S/(dr*dr)+1+L*(1+1/c))/(5*(V-L*H))
    tide=4096/(10935*(308-81*B(3).log()))
    row=next(t.split() for t in Path("certificates.txt").read_text().splitlines() if t.startswith("limit "))
    for token,value in zip(row[-5:],[c,tide,inertia,2*tide/(3*c**5),quad]):
        lo,hi=map(int,token.split("]")[0][1:].split(","))
        if not lo<value*10**42<hi:
            raise ValueError((token,value))
    print("PASS independent Buchdahl Gauss series and spin quadrature in all five archived intervals")

if __name__=="__main__":
    check()
