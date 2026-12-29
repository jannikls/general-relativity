from damped import *
def crit(m):
    A=C(3 if m==1 else 1)
    c=C(m)/2
    for i in range(7):
        eps=R('1e-14')
        v=angle(m,c,A)
        A=(A-eps*v/(angle(m,c,A+eps)-v)).mid()
    eps=R('1e-30')
    assert A.imag.is_zero()
    assert angle(m,c,A-eps).real>0 and angle(m,c,A+eps).real<0
    a=A.real+R(0,eps)
    z=-(a-R(7*m*m-9)/4).sqrt() if m==1 else I*(R(7*m*m-9)/4-a).sqrt()
    return C(a),C(z)
def maggamma(z,r=0,inv=False):
    # absolute upper bound on gamma or reciprocal on |x-z|<=r
    v=R(1)
    while not z.real-r>1:
        if inv:v*=up(z)+r
        else:
            assert lo(z)>r,(z,r)
            v/=lo(z)-r
        z+=1
    x=(z.real-r).lower()
    q=up(z.digamma())+r*(1/x+1/(x*x))
    return v*up(z.rgamma() if inv else z.gamma())*(r*q).exp()
def corr(t,z,y,j,U,V,phase):
    def ga(x,inv=False):return maggamma(x.get(),x.norm(1),inv)
    def low(x):
        r=lo(x.get())-x.norm(1)
        assert r>0
        return r
    def gp(z,inv):
        return ga(1-2*z,inv)**2*ga(R(5)/2-t-z,not inv)*ga(-R(3)/2-t-z,not inv)
    E=(-2*z*(-t).log())
    v=phase*(E.get().real+E.norm(1)).exp()*gp(-z,False)*gp(z,True)*V.norm()/low(U)
    v*=ga(1+y)*ga(y-j+2*z,True)
    for k in range(1,j+1):v/=low(y-k)
    return v
def trial(m,j,b,X):
    P,A,z=X
    w=(m-b*P)/2
    par=coeff(m,b,w,A)
    F=determinants(par,z,42,6)[0]
    return [angle(m,w*(1-b*b).sqrt(),A),F,j+R(1)/2+I*(P-m*b/(1+(1-b*b).sqrt()))-z]
def start(m,j):
    a,z=crit(m)
    return [(-I*(z-j-R(1)/2)).mid(),a.mid(),z.mid()]
def center(m,j,b):
    X=start(m,j)
    if not b.is_zero():
        for i in range(4):X,J=newton(lambda x:[y.mid() for y in trial(m,j,b,x)],X,R('1e-6'))
    return X
def zchart(m,j,bc,h,X,radii,detail=False):
    P,A,z=[c+const(r,i+1) for i,(c,r) in enumerate(zip(X,radii))]
    b=bc+const(h,4)
    a=(1-b*b).sqrt()
    w=(m-b*P)/2
    par=coeff(m,b,w,A)
    t,d,p,u=par
    G=angular(m,w*a,A)
    F,U,V,Tm=det(par,z,48,7)
    for x in Tm:assert lo(x.get())>x.norm(1),(x.get(),x.norm(1))
    y=j+R(1)/2+I*(P-m*b/(1+a))-z
    M0=M([[x.get(i) for i in (2,3)] for x in (G,F)])
    J=M0.inv()
    qa,qz=[(J[i,0]*G+J[i,1]*F-const(1,2+i)).norm() for i in range(2)]
    if not bc.is_zero():
        phase=(-2*z.ball().real*(2*(bc+R(0,h))).log()).exp().upper()
    elif m==2:
        a0,z0=crit(m)
        assert up(z0-X[2])<R('1e-27') and up(a0-X[1])<R('1e-27')
        assert h<R('.001')
        phase=(-2*(qz*radii[2]+R('1e-27'))*(2*h).log()).exp()
    else:
        phase=(2*h)**(-2*z.ball().real)
    Cb=corr(t,z,y,j,U,V,phase)
    center_y=j+R(1)/2+I*(X[0]-m*bc/(1+(1-bc*bc).sqrt()))-X[2]
    bound=(up(center_y)+m*(b/(1+a)-bc/(1+(1-bc*bc).sqrt())).norm()+qz*radii[2]+Cb)/radii[0]
    if detail:print('Z',m,j,*[v.str(4) for v in (bc,h,qa,qz,phase,Cb,bound,G.norm(2)/lo(G.get(2)),F.norm(2)/lo(F.get(3)))])
    assert up(y.get())+y.norm(1)<R('.1')
    assert lo(G.get(2))>2*G.norm(2) and lo(F.get(3))>2*F.norm(2)
    if m==1:
        assert -4<2*z.ball().real<-3
        assert -2*z.ball().real>3
    else:assert z.ball().imag>1
    if bc.is_zero():
        a0,z0=crit(m)
        assert up(z0-X[2])<R('1e-27') and up(a0-X[1])<R('1e-27')
        assert (qz*radii[2]+R('1e-27'))/h<18
        if m==1:assert Cb/phase<200
        else:assert Cb<R('.0005')
    return bound,qa,qz
