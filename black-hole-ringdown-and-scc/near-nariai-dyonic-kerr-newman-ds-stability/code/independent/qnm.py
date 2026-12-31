"""Numerical joint shooting for m=2, positive signed system. No C++ interface.
All polynomial arithmetic and Taylor recurrences use Acb. The truncation
error is tested by refinement, not enclosed. See Supplement.md.
"""
import json
from flint import acb, arb, acb_poly as Poly, ctx
ctx.prec=512
ctx.threads=1
I=acb(0,1)
X=Poly([0,1])

def models(M,Q,a,h,rp,rc,omega,lam):
    q=Q*Q
    Xi=1+h*a*a
    b=M*M-q*(1-h*a*a)
    k=(b*b+4*h*a*a*q*q).sqrt()
    e=2*q*a*a/(k+b)
    Z=(a*a+e)*omega-2*a*Xi
    # r and v=cos(theta). A scalar polynomial multiplies the derivative.
    P=X*X-e
    A=X*X+a*a
    D=A*(1-h*X*X)-2*M*X+q
    H=A*omega-2*a*Xi
    U=(M*e-q*X)*(1/Q)
    T=3*M*P*(1/(2*Q))+3*U
    coupling=2*I*Q*(M*X-q)*(Z/k)
    diag=P*(D.derivative()*arb("0.5")+I*H)+D*(2*I*q*Z/k-3*X)
    radial=(D*P,diag,T-U-lam*P-coupling,D*(-T-lam*P-U+coupling),-diag)
    mu=lambda r: acb(1)/2+I*H(r)/D.derivative()(r)
    eta=e/(a*a)
    L=X*X+eta
    B=(1-X*X)*(1+h*a*a*X*X)
    C=L*(B.derivative()*arb("0.75")-2*Xi+a*(1-X*X)*omega)-B*(3*X+2*q*Z/(a*k))
    E=M*eta/Q
    G=-(3*M*(X*X-eta)*(1/(2*Q))+2*M*Q*X*(Z/(a*k)))
    ang=(B*L,C,E-G-lam*L,B*(lam*L-E-G),B.derivative()*L*arb("0.5")-C)
    return (ang,arb(-1),arb(1),arb(3)/4,arb(7)/4),(radial,rp,rc,-mu(rp),mu(rc))

def shoot(eq,start,end,power,first,steps,order):
    """Continue an analytic germ by local powers. Terms contain step^n."""
    state=None
    for step in steps:
        x=Poly([start,step])
        D,A,B,C,F=(p(x) for p in eq)
        a,b,c,f=[step*p for p in (A,B,C,F)]
        if state is None:
            v=power*D[1]
            state=(acb(1),acb(0)) if first else (b[0]/(v-a[0]),acb(1))
            if not (a[0]*state[0]+b[0]*state[1]-v*state[0]).contains(0) or not (
                c[0]*state[0]+f[0]*state[1]-v*state[1]).contains(0):
                raise ValueError(('indicial equation',start, a[0], b[0],c[0],f[0],v,state))
            shift=0
        else:
            power=acb(0)
            shift=1
        terms=[state]
        stencil=[(a[j-shift],b[j-shift],c[j-shift],f[j-shift],D[j+1-shift])
                 for j in range(1,2+max(p.degree() for p in eq))]
        for n in range(1,order+1):
            u,v=acb(0),acb(0)
            for j,(aa,bb,cc,ff,dd) in enumerate(stencil[:n],1):
                g,h=terms[n-j]
                s=(n-j+power)*dd
                u+=(aa-s)*g+bb*h
                v+=cc*g+(ff-s)*h
            if shift:
                terms.append((u/(n*D[0]),v/(n*D[0])))
            else:
                z=(n+power)*D[1]
                det=(z-a[0])*(z-f[0])-b[0]*c[0]
                terms.append((((z-f[0])*u+b[0]*v)/det,((z-a[0])*v+c[0]*u)/det))
        state=tuple(map(sum,zip(*terms)))
        start+=step
    if not (start-end).contains(0):
        raise ValueError('missed match point')
    return state

def wedge(model,order):
    eq,left,right,pl,pr=model
    mid=(left+right)/2
    def march(start,power,first):
        dist=abs(mid-start)
        h=min(dist/2,(start/6 if left>0 else arb(1)/3))
        steps=[]
        u=start
        while abs(mid-u)>h*arb('1.01'):
            steps.append(h if mid>start else -h)
            u+=steps[-1]
            h=min(abs(u-start)*arb('0.32'),(u/5 if left>0 else arb('0.18')))
        steps.append(mid-u)
        return shoot(eq,start,mid,power,first,steps,order)
    u,v=march(left,pl,False)
    w,z=march(right,pr,True)
    return (u*z-v*w)/(max(abs(u),abs(v)).mid()*max(abs(w),abs(z)).mid())

def geom(L):
    M,Q,a=map(arb,('1','.4','.2'))
    h=1/arb(L)**2
    D=(X*X+a*a)*(1-h*X*X)-2*M*X+Q*Q
    def root(r):
        r=arb(r)
        for _ in range(14):
            r=(r-D(r).real/D.derivative()(r).real).mid()
        return r+arb('0 +/- 1e-140')
    return M,Q,a,h,root(2),root(L)

def block(x,c,a):
    x,c,a=map(arb,(x,c,a))
    d=1+c+x
    h=1/(1+x+x*x+c*d+a*a)
    return h*(1+x)*(1+c)*(x+c)/2,(h*x*c*d-a*a).sqrt(),a,h,arb(1),c

def residual(g,z,n):
    return [wedge(eq,n) for eq in models(*g,*z)]

def newton(g,z,n,iterations,debug=False):
    for k in range(iterations):
        eps=arb('1e-12')
        w,l=z
        f,v=residual(g,z,n)
        if debug: print(k,complex(w),complex(l),complex(f),complex(v),float(v.rad()))
        if not (v.rad()<arb('1e-27') and f.rad()<arb('1e-27')):
            raise ArithmeticError((n,f,v))
        p,q=residual(g,(w+eps,l),n)
        r,s=residual(g,(w,l+eps),n)
        a,b,c,d=(p-f)/eps,(r-f)/eps,(q-v)/eps,(s-v)/eps
        det=a*d-b*c
        z=((w-(d*f-b*v)/det).mid(),(l-(a*v-c*f)/det).mid())
    return z

def solve(g,seed):
    z=newton(g,seed,54,8)
    fine=newton(g,z,86,2)
    if not all(abs(x-y)<arb('1e-16') for x,y in zip(z,fine)):
        raise ArithmeticError(('refinement',z,fine))
    if not all(abs(v)<arb('1e-22') for v in residual(g,fine,112)):
        raise ArithmeticError(('residual',fine))
    return fine

def pair(v):
    return [f'{float(u):.13f}' for u in (v.real,v.imag)]

def run():
    report={}
    # Sarkar et al., arXiv:2611.09606v2, Tables II and III. Spectral column.
    for key,L,w,l,freq,sep in [
        ('II',15,'.390','4.171',('.389936072','-.084227083'),('4.171477860','.017000771')),
        ('III',15,'.489','-4.183',('.489254738','-.090072251'),('-4.183277042','-.012089645')),
        ('II',20,'.399','4.170',('.398840564','-.086193397'),('4.169550659','.017395288')),
        ('III',20,'.501','-4.182',('.500748600','-.092517838'),('-4.181672640','-.012406146'))]:
        g=geom(L)
        M,Q,a,h,r,c=g
        fac=1+h*a*a
        b=M*M-Q*Q*(1-h*a*a)
        e=2*Q*Q*a*a/(b+(b*b+4*h*a*a*Q**4).sqrt())
        seed=(acb(w, '-.085' if key=='II' else '-.091')*fac, acb(l, '.017' if key=='II' else '-.012'))
        om,la=solve(g,seed)
        # Compare frequencies directly after the time change. Also report
        # the empirical constant offset between separation conventions.
        err=abs(om/fac-acb(*freq))
        delta=acb(*sep)-la
        if not (err<arb('3e-9') and abs(delta-M*h*e/Q)<arb('7e-9')
                and abs(om-acb(*freq))>arb('1e-5')):
            raise ArithmeticError((key,L,om,la,err,delta))
        report[f'{key}-{L}']=dict(omega=pair(om/fac),lam=pair(la),ref= freq,
                        freq_err=f'{float(err):.3g}',shift=pair(delta),shift_prediction=pair(acb(M*h*e/Q)))
    for x,c,a in [('.21','1.01','.20'),('.215','1.02','.205'),('.22','1.03','.21')]:
        g=block(x,c,a)
        M,Q,a,h,r,c=g
        om0=2*a*(1+h*a*a)/(((r+c)/2)**2+a*a)
        seed=acb(om0+arb('1.24')*(c-1),-arb('.17')*(c-1)),acb('3.59')
        om,la=solve(g,seed)
        if not (om.imag<0 and abs(om-om0)<2*(c-1)):
            raise ArithmeticError(('block mode',om))
        report[x]=dict(omega=pair(om),lam=pair(la))
    return report

if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
