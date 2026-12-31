"""Numerical cross-check. No grproof, no L/S evolution, no certified tail assertion."""
from flint import arb as R, arb_series as PS, arb_mat, ctx
from pathlib import Path
import math
ctx.prec=360
def rhs(x,Y,d,p):
    # 4 pi rho_c = 1. m/r^3 rather than m/r. p denotes sigma.
    area,mu,y,w,e,h,v=Y # r²/x, mean density/3, rH'/H, w, w'/r, hp/r², vp/r^4
    t=1-x
    rho=t**d if d else 1
    s=p*t*t
    pr=s*rho
    r2=x*area
    red=1-2*mu*r2
    acc=mu+pr
    a=acc*r2/red
    T=(rho+pr)/red
    g0=(d+2)*p*red/((1+s)*area*acc)
    g=g0*t
    # Multiply the inverse sound speed by t*rho before evaluating near the surface.
    sound=d*(1+s)*t**(d-1)/((d+2)*p) if d else 0
    tide=(6-r2*(5*rho+9*pr)-y*(1+r2*(pr-rho)))/red+4*a*a-y*y
    k=(1+s)**(d+2)/6
    stress=r2*red*e*e*k
    motion=4*k*(rho+pr)*w*w
    hp=((rho+pr-2*mu)/acc-2-2*a)*h + ((motion-stress)/2-2*v)/acc+a*r2*(stress+motion)
    vp=(1+a)*(motion+stress)-2*acc*h/red-4*v
    return [(2*g-1)*area,g*(rho-3*mu),g*tide-g0*r2*sound/red,g*r2*e,
            g*((r2*T-5)*e+4*T*w),g*hp,g*vp]
def surface(d,p,degree=68,goal=59):
    b=R(1)/3
    vals=[2*(d+2)*p/((1+p)*(b+p)),b,R(2),R(1),4*(1+p)/5,R(0),(1+p)**(d+3)/6]
    ctx.cap=2
    J=[]
    for j in range(7):
        a=rhs(PS([0]),[PS([v,int(j==i)]) for i,v in enumerate(vals)],d,p)
        assert all(g[0].contains(0) for g in a)
        J.append([g[1] for g in a])
    X=R(0)
    for it in range(300):
        cols=[[v.mid()] for v in vals]
        for k in range(1,degree+1):
            ctx.cap=k+1 if it==0 else k
            xx=PS([X,1])
            z=rhs(xx,list(map(PS,cols)),d,p)
            if it==0:
                A=arb_mat([[k*int(i==j)-J[j][i] for j in range(7)] for i in range(7)])
                coef=A.solve(arb_mat([[a[k]] for a in z])).entries()
            else:
                coef=[(a/xx)[k-1]/k for a in z]
            for col,c in zip(cols,coef):
                assert c.is_finite()
                col.append(c.mid())
        # Estimate usable step from actual coefficients, no interval remainder bound.
        norm=max(max(abs(float(col[k])) for col in cols)**(1/k) for k in range(degree-5,degree+1))
        step=min(1-X,R(0.84*10**(-goal/degree)/norm))
        vals=[]
        for col in cols:
            v=R(0)
            for coeff in reversed(col):
                v=coeff+v*step
            vals.append(v.mid())
        X+=step
        if X==1: break
    else: raise RuntimeError(X)
    r2,mu,y,w,e,h,v=vals
    c=r2*mu
    if d==0: y-=3
    D=e*r2
    inertia=1/(2*c**3*(1+3*w/D))
    z=1/c-1
    g=z**2-1
    # Legendre Q2 and its derivatives from the degree-2 equation
    q0=((z+1)/(z-1)).log()/2
    q2=(3*z*z-1)*q0/2-3*z/2
    q2p=3*z*q0-(3*z*z-1)/(2*g)-R(3)/2
    dec=6*q2-2*z*q2p
    ddec=(4*q2p-2*z*dec/g)/c
    ratio=(2*z/c-g*y)/(y*dec-ddec)
    lam=8*ratio/15
    k2=lam*3*c**5/2
    # Match h and v using a unit surface homogeneous metric perturbation.
    V=-c*(y+2+2*c/(1-2*c))/2
    scale=36/(D*D*(1-2*c))
    K=arb_mat([[dec,-1],[-2*q2p,-V]]).solve(arb_mat([[h*scale-1-1/c],[v*r2*scale+1]]))[0,0]
    return [c,k2,inertia,lam,1+8*c**4*K/5],it+1
def parse(x):
    ab,e=x.split('e-')
    return [R(a)/10**int(e) for a in ab[1:-1].split(',')]
if __name__=='__main__':
    data=Path('certificates.txt').read_text().splitlines()
    for row in data:
        kind,i,t,*digits=row.split()
        if kind=='limit': continue
        p=R(t)/100 if kind=='grid' else sum(parse(digits[0]))/2
        ans,steps=surface(int(i),p)
        for out,a in zip(ans,digits[-5:]):
            lo,hi=parse(a)
            if not lo<out<hi: raise ValueError((row[:18],out,lo,hi))
        print(kind,i,t,steps,'inside',*(v.str(48,radius=False) for v in ans))
    print('PASS 52 finite rows, 260 values (numerical, high precision)')
