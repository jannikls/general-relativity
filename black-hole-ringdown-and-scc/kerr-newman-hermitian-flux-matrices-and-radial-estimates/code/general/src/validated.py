"""Validated flux solver derived from flux.py. The optional interval pass
encloses the eigenvalue and both signs of m. The projected growth bound
accounts for the noncommuting diagonal radial denominator."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from spectrum import *
from flint import acb as Z, acb_mat as MatZ, acb_poly as Poly
i=Z(0,1)

def pad(err):
    t=R(0,err.abs_upper())
    return Z(t,t)

def chain(factors):
    if len(factors)==1: return factors[0]
    p=len(factors)//2
    return chain(factors[p:])*chain(factors[:p])

def solve(a,Q,m,f,br,balls):
    q,A=Q**2,a**2
    D=1-q
    kappa=D-A
    rp=1+kappa.sqrt()
    w=a*m*f/(100*(rp**2+A))
    if balls:
        L=witnesses(Q,a*w,m,62,1)[br<0]
        assert L.rad()<R("1e-66")
    else:
        L=witnesses(Q,a*w,m,30,1)[br<0].mid()
    K,N,c=constants(Q,L,a*w,m,w)
    b,B,C=2*Q/D,2*q/D,3/(2*Q)
    j=a*m
    a1=b*w
    a0=Z(-a1*q,C-L)
    g0=Z(-a1*q,C+L)
    h2=-2*i*w*(1+B)
    h1=4+4*i*B*w
    h0=-4-2*i*(w*(A+B*(A+q))-j)
    def coeff(x):
        return (a0+a1*x,g0+a1*x,(x-1)**2-kappa,2*(x-1),
                (h2*x+h1)*x+h0,2*h2*x+h1)
    def form(x):
        al,ga,d,dp,H,Hp=coeff(x)
        delta=Poly([d,dp,1])
        alpha=Poly([al,a1])
        gamma=Poly([ga,a1])
        V=Poly([w*(x*x+A)-j,2*w*x,w])
        h=Poly([H,Hp,h2])
        t=delta.derivative()-i*(2*V+B*w*delta)
        p,y=Poly([1]),Poly([0])
        for k in range(3):
            u=t-k*delta.derivative()
            p,y=(delta*p.derivative()+u*p+gamma*y,
                 delta*(y.derivative()+alpha*p)+(u-h)*y)
        X=-i*p[0].conjugate()
        Y=-i*y[0].conjugate()
        T=(H.conjugate()*Y+i*d*y[1].conjugate()-d*al.conjugate()*X)/ga
        assert X.imag.contains(0) and T.imag.contains(0)
        return MatZ([[X.real,Y.conjugate()],[Y,T.real]]),d
    # Cauchy majorants for the horizon Frobenius series and ordinary
    # center Taylor series. Each series is already multiplied by step^n.
    rho=R(3)/4
    def tail(x,y):
        return max(u.abs_upper() for u in x[-3:]+y[-3:])*rho/(1-rho)
    def horizon():
        al,ga,_,dp,H,Hp=coeff(rp)
        t=(rp-1)/3
        X,Y=[Z(1)],[ga/H]
        n=200
        for k in range(1,n+1):
            X.append(t*(al*Y[k-1]+(a1*t*Y[k-2] if k>=2 else 0))/k)
            Y.append((ga*X[k]+t*(a1*X[k-1]-(Hp+k-1)*Y[k-1])
                      -(h2*t*t*Y[k-2] if k>=2 else 0))/(H+dp*k))
        v=t/rho
        assert (abs(al)*v+abs(a1)*v*v)/(n+1)<1
        assert (abs(ga)+v*(abs(a1)+abs(Hp))+v*v*abs(h2))/(n+1)+v<dp
        err=pad(tail(X,Y))
        return rp+t,MatZ([[sum(X)+err],[sum(Y)+err]])
    def transition(x,t):
        al,ga,d,dp,H,Hp=coeff(x)
        # Second coordinate is x times w# with x held fixed.
        u,v=t*al/x,t*t*a1/x
        c0,c1=t*x*ga/d,t*t*x*a1/d
        p0,pfirst,psecond=-H*t/d,-Hp*t*t/d,-h2*t**3/d
        l0,l1=-dp*t/d,-t*t/d
        n=215
        assert (abs(u)/rho+abs(v)/rho**2)/(n+1)<1
        assert ((abs(c0)+abs(p0))/rho+(abs(c1)+abs(pfirst))/rho**2+abs(psecond)/rho**3)/(n+1)+abs(l0)/rho+abs(l1)/rho**2<1
        def col(U,V):
            X,Y=[Z(),Z(),U],[Z(),Z(),V]
            for k in range(n):
                xx=(u*Y[-1]+v*Y[-2])/(k+1)
                yy=(c0*X[-1]+c1*X[-2]+(p0+k*l0)*Y[-1]+(pfirst+(k-1)*l1)*Y[-2]+psecond*Y[-3])/(k+1)
                X.append(xx)
                Y.append(yy)
            err=pad(tail(X,Y))
            return sum(X)+err,(sum(Y)+err)/x
        c,d=col(Z(1),Z())
        e,g=col(Z(),Z(x))
        return MatZ([[c,e],[d,g]])
    def infinity():
        # Factor exp(i*k*r) r^p, use U=(w,r*w#). The phase at R is
        # irrelevant and chosen to be 1. Bound the exact Jost tail by
        # variation of constants in the constant eigenbasis.
        R0=R(190)/abs(w)
        ik=i*w*(2+B)
        p=4*i*w
        o=i/Q
        d0=A+q
        H0=MatZ([[0,a1],[a1,-h2]])
        H1=MatZ([[0,a0],[g0,1-h1]])
        H2=MatZ([[0,0],[0,-2-h0]])
        H3=MatZ([[0,0],[0,d0]])
        I2=MatZ([[1,0],[0,1]])
        D1=MatZ([[0,0],[0,-2]])
        D2=MatZ([[0,0],[0,d0]])
        T=MatZ([[1,1],[i*Q,o]])
        inv=T.inv()
        def norm(X):
            return max(sum(X[j,k].abs_upper() for k in range(X.ncols())).upper() for j in range(2))
        E=MatZ([[0,0],[0,1]])
        assert R0>2 and d0>0 and d0<1
        growth=norm(inv*(H1-D1*H0)*T)+norm(inv*(H2-D2*H0)*T)/R0+norm(inv*H3*T)/R0**2
        gamma=growth*(1+2*norm(inv*E*T)/(R0-2))
        assert gamma>0
        n=150
        assert n>gamma, gamma
        B1=H1-ik*D1-p*I2
        B2=H2-ik*D2-p*D1
        B3=H3-p*D2
        assert (MatZ([[1,o]])*B1*MatZ([[1],[o]]))[0,0].contains(0)
        F=[MatZ([[1],[o]])]
        def term(j,k):
            if k<0 or k>=len(F): return MatZ(2,1)
            return ([None,B1+k*I2,B2+k*D1,B3+k*D2][j-k]*F[k])/R0**(j-k)
        for k in range(1,n+1):
            rhs=term(k,k-1)+term(k,k-2)+term(k,k-3)
            extra=(term(k+1,k-1)+term(k+1,k-2))*R0
            row=MatZ([[1,o]])*(B1+k*I2)
            v0,v1=row[0,0],row[0,1]
            det=-ik*v1-a1*v0
            rhsFirst,r2=-rhs[0,0],-extra[0,0]-o*extra[1,0]
            F.append(MatZ([[(rhsFirst*v1-a1*r2)/det],[(-ik*r2-rhsFirst*v0)/det]]))
        rem=sum(norm(term(k,k-1)+term(k,k-2)+term(k,k-3)) for k in range(n+1,n+4))
        eps=norm(T)*norm(inv)*R0*rem/((1-2/R0)*(n-gamma))
        val=sum(F,MatZ(2,1))
        dv=(ik+p/R0)*val-sum((k*F[k] for k in range(n+1)),MatZ(2,1))/R0
        al,ga,delta,_,h,_=coeff(R0)
        assert abs(dv[0,0]-al*val[1,0]/R0)<R("1e-63")
        assert abs(dv[1,0]-val[1,0]/R0-(R0*ga*val[0,0]-h*val[1,0])/delta)<R("1e-63")
        err=pad(eps)
        return R0,MatZ([[val[0,0]+err],[(val[1,0]+err)/R0]]),eps,gamma
    def move(x,vec,sign):
        factors=[]
        while True:
            h=min((x-rp)/5,5/((B+2)*abs(w))).mid()
            last = h>=abs(x-3)
            t=(3-x if last else sign*h)
            factors.append(transition(x,t))
            if last: break
            x+=t
        return chain(factors)*vec
    x,v=horizon()
    H=move(x,v,1)
    x,v,eps,gamma=infinity()
    O=move(x,v,-1)
    mat,d=form(R(3))
    def pair(U,V):
        return (MatZ([[U[0,0].conjugate(),U[1,0].conjugate()]])*mat*V)[0,0]
    vp=w*(rp**2+A)-j
    Ih=-8*vp*(kappa+vp**2)
    Io=D*c/(q*w**3)
    In=-8*D*w**3
    fh,fo=pair(H,H),pair(O,O)
    W=H[0,0]*O[1,0]-H[1,0]*O[0,0]
    ain2=(abs(W)*d**2*Q/D)**2
    aout2=abs(pair(O,H)/fo)**2
    amp=-Io*aout2/(In*ain2)-1
    # Intersect the two equivalent gains only after computing both amplitudes.
    # The independent law errors below use the original uncontracted inputs.
    gain=-Ih/(In*ain2)
    assert gain.overlaps(amp)
    amp=amp.intersection(gain)
    assert amp.rad()<R("1e-45")*abs(amp)
    errs=[fh/Ih-1,fo/Io-1,(Ih-Io*aout2)/(In*ain2)-1,
          (-mat.det()/(8*c*d**4))-1]
    worst=max(v.abs_upper() for v in errs)
    assert all(v.contains(0) for v in errs) and worst<R("1e-45"), (errs,eps,gamma,amp)
    assert (amp>0 if 0<f<100 else amp<0)
    return [L.str(110),amp.str(55),*(v.abs_upper().str(7) for v in errs),
            eps.str(7),gamma.str(8)],worst

def run(path,balls):
    t=time.monotonic()
    mx=R(0)
    n=amp=0
    with open(path,'x') as out:
        print("10a 10Q m pct branch lambda amplification horizon out in determinant JostTail growth",file=out)
        for ap,qp in [(5,5),(9,4),(7,7),(3,8)]:
            for m,pct,br in [(1,80,1),(2,95,1),(2,95,-1),(1,90,-1),(2,120,1),(2,-70,1)]:
                pair=[]
                for sign in ([1,-1] if balls else [1]):
                    data,err=solve(R(ap)/10,R(qp)/10,sign*m,pct,br,balls)
                    n+=1
                    amp+=int(R(data[1])>0)
                    mx=max(mx,err)
                    print(ap,qp,sign*m,pct,br,*(v.replace(' ','') for v in data),file=out,flush=True)
                    pair.append([R(x) for x in data[:2]])
                if balls: assert all(x.overlaps(y) for x,y in zip(*pair))
                print(ap,qp,m,pct,br,data[1],err.str(6),flush=True)
    assert (n,amp)==((48,32) if balls else (24,16))
    print("PASS",n,"balls" if balls else "fixed",amp,"amplified; max relative enclosure",mx.str(10))
    print("seconds",time.monotonic()-t,"ru_maxrss_native",resource.getrusage(0).ru_maxrss)

if __name__=="__main__":
    setup(sys.argv[1])
    print("GROWTH G*(1+2*norm(T^-1 E22 T)/(R0-2)); upper endpoints before maximum")
    run('validated/flux'+sys.argv[1]+'.dat',False)
    run('validated/interval'+sys.argv[1]+'.dat',True)
