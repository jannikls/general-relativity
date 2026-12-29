"""Singular limit of both projected rows. See the manuscript for the uniform estimates."""
from certificate import *
def verify():
    a,r,l=S.symbols('a rho ell')
    expr=poly.as_expr().xreplace({s:r*q,h:a/k,c:k*c,w:k*w,v:k*v,mm:k*mm,jj:k*jj})
    scaled=S.cancel(expr)
    assert S.denom(scaled).subs(k,0)!=0
    assert S.cancel(scaled-scaled.subs(k,-k))==0
    P0=L*(L-2)*c/4+mm-L*(jj+4*w)/2
    R0=P0+L*w+(L-1)*v
    leading=S.cancel(scaled.subs(k,0))
    assert S.cancel(leading-L*ff+a*R0)==0
    coeff=S.Poly(leading.subs(a,1+T),T)
    plim=sum((r-1)/(r-1+i)*coeff.nth(i)*(-1)**i for i in range(4))
    assert S.cancel(plim-L*ff+R0/r)==0
    # Constraints at the flat cone: uA and uu-ur respectively.
    tl=2*jj+4*w
    ua=jj+2*w+P0-v-2*ff
    mass=P0-v-L*(w+v)
    assert S.cancel(R0-4*ff-(2*ua-mass-tl))==0
    assert S.cancel((plim-(L-4/r)*ff-tl/r)+(2*ua-mass)/r)==0
    # scalar first nonzero induced metric coefficient, divided by k
    LL=l*(l+1)
    n=l+1
    cm=4/(n**2*(n+1))
    jm,wm,vm,m0=l/n,1/n,-l/n,l/n
    for e in [n*m0-l,(n-1)*wm-jm,(n+2)*jm-(LL-2)*n*cm/2-l+2*m0-2,
              (n+1)*vm-LL*(LL-2)*cm/4-(LL/2+1)*m0+LL*(jm+4*wm)/2,
              n*(n+1)*cm-2*jm-4*wm+2*m0,
              n*(n+1)*cm-4/n,(-2*jm-2*m0-4*vm-4*wm)/4+1/n]:
        assert S.cancel(e)==0
    print('Flat limit polynomial, cone constraints and scalar-induced curvature PASS. rho = 4/L')
if __name__=='__main__':verify()
