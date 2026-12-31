"""Exact shock construction, real-ball enclosures and independent complex-ball quadrature."""
from arb_env import arb,flint
import sympy as s
import json
from algebra import eq
from pathlib import Path
from flint import acb

cases=[
    ('fast',10,12,1,4,1,'FM'),
    ('slow',1,18,2,1,1,'NS'),
    ('switch-on',3,4,0,1,-1,'FA'),
    ('switch-off',1,19,1,0,1,'AS'),
    ('intermediate',1,6,2,-1,1,'MS'),
    ('Euler',None,4,0,0,1,'FS')]
sig=[-1,1,1,1]
def check(cond,msg):
    if not cond: raise ArithmeticError(msg)

def tiny(x):
    check(x.is_finite() and 0 in x and abs(x)<arb('1e-72'),x)

def show(x):
    check(x.is_finite() and x.rad()<arb('1e-72'),x)
    y=x.str(68)
    check(arb(y).contains(x) and arb(y).rad()<arb('1e-57'),y)
    return y

def ball(x):
    p,q=s.fraction(x)
    return arb(int(p))/int(q)

def solve(j,m,a,b,sign):
    h=s.Symbol('h2')
    g=s.Rational(6,5)
    dp=(m*(h-1)-g+1)/4
    if j:
        J=j*j
        A=J*(b*h/m-a*g)/(b-a)
        Z=2*(J*(g-h/m)-dp)/(b*b-a*a)
        eq((J*g-A)*a,(J*h/m-A)*b)
        if a==0: eq(A,J*h/m)
        if b==0: eq(A,J*g)
        eq(J*g+a*a*Z/2,J*h/m+dp+b*b*Z/2)
        E=(g**2*(1+J)-h**2*(1+J/s.Integer(m)**2))*A+J*(g**2*a*a-h**2*b*b/m**2)*Z
    else:
        E=h*h-g*g-(g+h/m)*dp
        J=dp/(g-h/m)
        eq(g*g*(1+J)-h*h*(1+J/m**2),-E)
        A=Z=s.Integer(0)
    poly,=[p for p,n in s.factor_list(E,h)[1] if p.as_poly(h).degree()==2]
    eq(s.rem(E,poly,h),0)
    c,d,e=map(ball,poly.as_poly(h).all_coeffs())
    disc=d*d-4*c*e
    check(disc>0 and c>0,'root')
    H=(-d+sign*disc.sqrt())/(2*c)
    tiny(c*H*H+d*H+e)
    def ev(x):
        f=arb(0)
        for coeff in s.Poly(x,h).all_coeffs(): f=H*f+ball(coeff)
        return f
    N,Y=ev(A),ev(Z)
    G=ball(g)
    if j:
        check(N>0 and Y>0,'fields')
        j=arb(j)
    else:
        j=(ev(dp)/(G-H/m)).sqrt()
    check(H>1 and j>0,'shock')
    return j,G,H,N.sqrt(),Y.sqrt(),dict(polynomial=str(poly),sign=sign,Bn2=str(A),scale2=str(Z),energy=str(s.factor(E)))

def dot(u,b):
    return sum(sg*x*y for sg,x,y in zip(sig,u,b))

def flux(r,p,u,b):
    M=dot(b,b)
    return [r*u[1]]+[(r+4*p+M)*u[1]*u[i]+(p+M/2)*(i==1)-b[1]*b[i] for i in range(4)]+[u[1]*b[i]-u[i]*b[1] for i in range(4)]

def curved_flux(r,p,u,b):
    # Rebuild and contract the coordinate tensors independently, in ingoing Kerr-Schild.
    q=arb(1)/3
    normal=arb(3).sqrt()
    def change(v):
        return [normal*v[0]+2*v[1]/normal,v[1]/normal,v[2]/3,v[3]/3]
    u,b=change(u),change(b)
    def inner(x,y):
        return q*(-x[0]*y[0]+2*x[0]*y[1]+2*x[1]*y[0]+5*x[1]*y[1])+9*(x[2]*y[2]+x[3]*y[3])
    tiny(inner(u,u)+1)
    tiny(inner(u,b))
    B=inner(b,b)
    gx=[2*q,q,arb(0),arb(0)]
    return [normal*x for x in [r*u[1]]+[
        (r+4*p+B)*u[1]*u[i]+(p+B/2)*gx[i]-b[1]*b[i] for i in range(4)]+[
        u[1]*b[i]-u[i]*b[1] for i in range(4)]]

def state(j,r,h,N,Y,region):
    r=arb(r)
    p=r*(h-1)/4
    R=j/r
    tangent=R*Y/N if N>0 else arb(0)
    W=(1+R*R+tangent*tangent).sqrt()
    u=[W,R,tangent,arb(0)]
    b=[R*N+tangent*Y,W*N,W*Y,arb(0)]
    B=dot(b,b)
    tiny(B-N*N-Y*Y)
    tiny(dot(u,u)+1)
    tiny(dot(u,b))
    F=flux(r,p,u,b)
    S=3*p.log()-4*r.log()
    c=(h-1)/(3*h)
    x=R*R/(1+R*R)
    a=B/(r*h+B)
    y=b[1]**2/((1+R*R)*(r*h+B))
    L=a+c*(1-a+y)
    fast=(L+(L*L-4*c*y).sqrt())/2
    slow=c*y/fast
    check(0<c and c<1 and x>0 and x<1 and fast<1,'causality')
    check(region in {'F','M','N','S','A'},'unknown speed interval')
    if region=='F':check(x>fast,'superfast')
    if region=='M':check(y<x and x<fast,'between fast and Alfven')
    if region=='N':check(slow<x and x<y,'between Alfven and slow')
    if region=='S':check(x<slow if N>0 else x<c,'subslow or Euler')
    if region=='A':
        tiny(x-y)
        check(slow<x and x<fast and Y*Y>0,'switch ordering')
    check((x-fast)*(x-slow)!=0 and abs((x-fast)*(x-slow))>0,'planar determinant')
    data={k:show(v) for k,v in dict(rho=r,h=h,p=p,s=S,Bt=Y,Bn=N,cs2=c,
        normal2=x,alfven2=y,fast2=fast,slow2=slow,planar=(x-fast)*(x-slow)).items()}
    data.update(u=list(map(show,u)),b=list(map(show,b)),region=region)
    return [r,p]+u[1:]+b[1:],F,S,data,curved_flux(r,p,u,b)

def integrate(left,right,F):
    # Linear interpolation of independent rest-tetrad coordinates in a fixed frame.
    delta=[b-a for a,b in zip(left,right)]
    dr,dp,*rest=delta
    du,db=rest[:3],rest[3:]
    def integrand(t,analytic):
        r,p,*sp=[a+t*d for a,d in zip(left,delta)]
        v,B=sp[:3],sp[3:]
        W=(1+sum(x*x for x in v)).sqrt(analytic=analytic)
        dW=sum(x*y for x,y in zip(v,du))/W
        b0=sum(x*y for x,y in zip(v,B))/W
        db0=(sum(x*y+z*k for x,y,z,k in zip(du,B,v,db))-b0*dW)/W
        u,b=[W]+v,[b0]+B
        inv=r/p
        dinv=(dr-inv*dp)/p
        dV=[dinv-3*dp/p+4*dr/r]
        for field,dfield in [(u,[dW]+du),(b,[db0]+db)]:
            dV.extend(sg*(dinv*x+inv*y) for sg,x,y in zip(sig,field,dfield))
        return sum(d*(f-a) for d,f,a in zip(dV,flux(r,p,u,b),F))
    tol=arb('1e-88')
    value=acb.integral(integrand,0,1,abs_tol=tol,rel_tol=tol)
    tiny(value.imag)
    return value.real

def run():
    output={}
    for name,j,m,a,b,sg,regions in cases:
        j,G,H,N,Y,exact=solve(j,m,a,b,sg)
        l,F,s1,d1,C1=state(j,1,G,N,a*Y,regions[0])
        r,Q,s2,d2,C2=state(j,m,H,N,b*Y,regions[1])
        residual=[x-y for x,y in zip(Q,F)]
        curved=[x-y for x,y in zip(C2,C1)]
        for x in residual+curved:tiny(x)
        for x in residual+curved: check(abs(x)<arb("1e-100"),x)
        check(s2>s1 and r[1]>l[1] and G>H/m,'compression and entropy')
        if name in ('fast','slow'):
            check(arb(d1['u'][0])>(10 if name=='fast' else 6),'incoming Lorentz factor')
        mass=j*(s2-s1)
        integral=integrate(l,r,F)
        tiny(integral-mass)
        check(abs(integral-mass)<arb("1e-88"),integral-mass)
        check(integral>0,'defect')
        output[name]=dict(exact=exact,j=show(j),m=m,a=a,b=b,left=d1,right=d2,
            kerr_schild=list(map(show,curved)),residuals=list(map(show,residual)),ds=show(s2-s1),mass=show(mass),
            integral=show(integral),difference=show(integral-mass))
        print(name,regions,'j[s]',show(mass),'quadrature error',show(integral-mass),flush=True)
    return json.dumps(output,indent=2)+'\n'

if __name__=='__main__':run()
