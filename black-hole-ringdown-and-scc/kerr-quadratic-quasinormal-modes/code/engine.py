"""Bilateral Teukolsky determinants. All proof arithmetic uses Arb."""
if not __debug__: raise RuntimeError("Assertions required")
from pathlib import Path
import sys
import ode
import flint
from flint import acb as C, arb as R, acb_poly as P, acb_mat as M, ctx
assert flint.__version__=='0.9.0'
I=C(0,1)
ctx.prec=168
def box(r):return C(R(0,r),R(0,r))
def up(x):return C(x).abs_upper()
def lo(x):return C(x).abs_lower()
def angle(m,c,A,N=48):
    # angular backwards tail |r_n|<=6/n for n>N
    V,Z=ode.angular_parameters(m,c,A)
    assert 2*abs(c)<3 and abs(Z)+abs(V)/N+12*(1+(m+3)*R(1)/N)<R(N)/2
    r=box(R(6)/(N+1))
    for k in range(N,0,-1):
        upper,diag,lower=ode.angular_row(k,m,c,V,Z)
        r=-lower/(diag+upper*r)
    return V+ode.angular_row(0,m,c,V,Z)[0]*r
def coeff(m,b,w,A):
    a=(1-b*b).sqrt()
    return ode.radial_parameters(m,b,w,A,a,I)
def tail(par,z,s,N,L,details=False):
    t,d,p,u=par
    h=t-R(5)/2+z
    y=P([0,1]); l=1+y; g=1+2*y
    k=s+h*y
    ref=1+2*s*z*y
    den=ref*l*(l+2*s*z*y)
    # D E_n - B E_{n+1} + F E_{n+2}
    B=(k*(k+(5-2*t-d*t)*y)+u*y*y)*l*(l+2*s*z*y)
    j=k+(1 if s==1 else 0)*y
    F=t*j*((p+d)*y-d*j)*(j-2*t*y)*y
    r=R(1)/N
    def norm(poly,start=0):
        v=R(0)
        for i in range(poly.degree(),start-1,-1):v=v*r+up(poly[i])
        return v
    low=(1-2*up(z)*r)**2
    assert 2*up(z)*r<1
    a=norm(B-den-F,2)/low
    c=norm(F)*1/low
    # coefficient of y^1 in B-den-F vanishes
    gain=1-c-a*r/(L+1)
    assert gain>0
    lg=l*g
    D=den*lg**L
    U=B*g**L
    V=F*l**L
    res=D-U*l**L+V*g**L
    poly=[C(1)]
    for i in range(1,L+1):
        # diagonal in row i+1 exactly i
        v=-res[i+1]/i
        poly.append(v)
        res+=(D-U*l**(L-i)+V*g**(L-i))*(P([0]*i+[v]))
    e=norm(res,L+2)/low/gain
    if details:print('tail',N,L,a,c,e*r**(L+1)/(L+1))
    def val(n):
        x=R(1)/n
        return P(poly)(C(x))+box(e*x**(L+1)*(x+R(1)/(L+1)))
    return val(N),val(N+1)
def side(par,z,s,N,L,details=False):
    t,d,p,u=par
    h=t-R(5)/2+z
    v,w=tail(par,z,s,N,L,details)
    for n in range(N-1,0,-1):
        k=h+s*n
        j=k+int(s==1)
        v,w=v+((ode.diagonal(h,t,d,u)-d*t*s*n)*v-t*j*(p+d-d*j)*(j-2*t)*w/((n+1)*(n+1+2*s*z)))/(n*(n+2*s*z)),v
    j=h+int(s==1)
    return v,t*j*(p+d-d*j)*(j-2*t)*w/(1+2*s*z)
def determinants(par,z,N,L,details=False):
    t,d,p,u=par
    h=t-R(5)/2+z
    a,b=side(par,z,1,N,L,details)
    c,e=side(par,z,-1,N,L,details)
    f,g=side(par,-z,1,N,L,details)
    k,r=side(par,-z,-1,N,L,details)
    return ((ode.diagonal(h,t,d,u))*a-b)*c-e*a,a*k,c*f,(a,c,f,k)
def pair(t,z):
    return (1-2*z).gamma()**2*(R(5)/2-t-z).rgamma()*(-R(3)/2-t-z).rgamma()
def point(m,X,N=64,L=10,details=False):
    w,A,z=X
    par=coeff(m,R(0),w,A)
    t,d,p,u=par
    F,U,V,T=determinants(par,z,N,L,details)
    J=pair(t,z)*U*((p.log()+(-t).log())*2*z).exp()
    K=pair(t,-z)*V
    if details:print('F,U,V,T',F,U,V,T,'ratio',J/K)
    return [angle(m,w,A,max(48,N)),F,J-K]
seeds=[(2,['0.50346','-0.7074','2.8745','2.423','-0.01444','-1.05704']),
 (1,['0.5814','-0.0383','3.0208','0.07877','1.656','0.228']),
 (1,['0.53885','-0.1186','3.11546','0.237','1.929','0.379'])]
def seed(k):
    m,x=seeds[k]
    return m,[C(*x[i:i+2]).mid() for i in (0,2,4)]
def newton(fun,X,eps):
    r=fun(X)
    J=M([[(a-b)/eps for a,b in zip(fun([x+eps*int(i==j) for j,x in enumerate(X)]),r)] for i in range(len(X))]).transpose()
    v=J.solve(M([[x] for x in r]))
    return [(x-v[i,0]).mid() for i,x in enumerate(X)],J
