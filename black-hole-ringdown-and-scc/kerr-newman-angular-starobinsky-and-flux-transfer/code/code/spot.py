"""Fresh complex powers for endpoints, exact Taylor jets and direct small-Q cancellation."""
from flint import fmpq as R, arb, acb, ctx
from fractions import Fraction
import json
ctx.threads=1
def require(cond,case):
    if not cond: raise ArithmeticError(case)
def num(x):
    y=Fraction(x)
    return arb(R(y.numerator,y.denominator))
def endpoint(i,a,q,w,m):
    a,w=num(a),num(w)
    Q2=num(q)**2 if q is not None else num('99/100')-a**2
    sig=(1-a**2-Q2).sqrt()
    xi=(w*(2+2*sig-Q2)-m*a)/sig
    # Mellin transforms with the complex Abel phase intact. Use non-unit channels.
    def mellin(z): return z.gamma()*acb(0,-w)**(-z)
    T,I=acb(2,-3),acb(-1,4)
    h=2*sig*T*mellin(acb(2,-xi))
    incoming=I*mellin(acb(0,-4*w))
    J=w*sig*abs(h)**2/(16*(1-Q2)*w*abs(incoming)**2)
    F=(sig/w)**3*xi*(1+xi**2)*13/((1-Q2)*17)
    ref=(-8*arb.pi()*w).expm1()/(-2*arb.pi()*xi).expm1()
    err=J/F/ref-1
    require(err.contains(0) and abs(err)<arb(2)**(36-ctx.prec),('Mellin',i,err))
    if m==0:
        gap=((-8*arb.pi()*w).exp()-(-2*arb.pi()*xi).exp())/(-(-2*arb.pi()*xi).expm1())
        require(ref>0 and (gap>0 if i!=133 else ref.contains(1)),i)
    if i in (82,129,133):print('row',i,'J/F',(J/F).str(45),'residual',err.str(5))
    return abs(err).upper()
rows=json.load(open('grid.json'))
data=[(i,a,q,w,m) for i,_,a,q,w,l,m in rows]
data.extend([(132,'9/10',0,'1/10',0),(133,0,0,'1/10',0),(134,'99/100',0,'1/100',0),
             (135,'-7/10','-1/4','1/1000000',0),(136,'1/2','-1/3',8,0)])
for ctx.prec in (256,512):
    print(ctx.prec,len(data),'max endpoint residual',max(endpoint(*z) for z in data).str(7))
# Exact power series near interior point U, no symbolic matrix transport.
def jet(x,L,k,U,P,V):
    h=(1+x)*k/2; c=R(3,2); s=1-U*U
    p,v=[R(P)],[R(V)]
    for n in range(4):
        p0,v0=p[n],v[n]
        pp=p[n-1] if n else 0
        vp=v[n-1] if n else 0
        vv=v[n-2] if n>=2 else 0
        p.append((h*p0+((c-L+x*k*U)*v0+x*k*vp)/x)/(n+1))
        v.append(((c+L+x*k*U)*p0+x*k*pp+4*U*v0+4*vp-h*(s*v0-2*U*vp-vv)
                    +2*U*n*v0+(n-1)*vp)/(s*(n+1)))
    b=[s*p[i]-(2*U*p[i-1] if i else 0)-(p[i-2] if i>=2 else 0) for i in range(5)]
    d=k*(1-x)/2
    Vout=x*x*(6*b[3]+6*d*b[2]+3*d*d*b[1]+d**3*b[0])
    deriv=x*x*(24*b[4]+18*d*b[3]+6*d*d*b[2]+d**3*b[1])
    Pout=(s*deriv-(4*U+h*s)*Vout)/(c+L-x*k*U)
    return Pout,Vout
def matrix(x,L,k,U):
    c=R(3,2); s=1-U**2
    def a(K):
        return ((L-c)*(L*L-c*c+2*x)+K*K*x*x*(1+c-2*x-L)
           +U*x*K*(L*L-x*x*K*K+(1-2*x)*L+3*x-R(15,4))
           -s*K*K*x*(1-x)**2*(L-c+U*K*x))
    d=U**2*(1-x)**2
    h=k*((1-2*x)*L**2+(4*x-3)*L-c*x+c*c+k*k*x*x*(x*x-d))
    j=k*((x*x-2*x)*L**2+L*x*x-R(15,4)*x*x+R(9,2)*x+k*k*x*x*(1-d))
    return [(a(k),j),(s*h,a(-k))]
for i in range(1,51):
    args=R(i,51),R(-i,11),R((-1)**i*i,7),R(i-23,30)
    require([jet(*args,1,0),jet(*args,0,1)]==matrix(*args),args)
print('50 matrices, 100 independent input jets exact')
ctx.prec=1024
for sign in (-1,1):
    for E,z,w in [(4,2,3),(10,-1,2),(-2,3,7)]:
        Q=arb(2)**-70
        c=3/(2*Q); t=2*z*Q/(1-Q**2)
        lam=sign*(c*c+E).sqrt()
        X=lam*lam-t*t; g=1/Q-2*Q
        N=(lam-c)**2*(X-c*c+2)**2-t*t*(X*X-(2*c*c-g*g)*X-g*(3/Q**2-2)*lam+117/(16*Q**4)-3/Q**2-3)
        if sign>0:
            err=9*N/Q**2+144*w*w-((E*(E+2))**2-8*z*z*E*(5*E-6)+144*z**4+144*w*w)
        else:
            err=Q**2*N/9-((E+2)**2-4*z*z)
        require(abs(err)<arb(2)**-110,err)
        print('branch',sign,E,z,w,'finite charge error',err.str(9))
print('PASS')
