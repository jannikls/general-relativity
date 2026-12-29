from models import *
B0=R(19999).sqrt()/10000
def ratio(m,b,w,z,domain):
    # d^(2z) Gamma(Y)/Gamma(X), X=1/2-z-i(2w-am)/b, Y=X+2z.
    g=I*(2*w-m*(1-b*b).sqrt())
    sign=1 if m==2 else -1
    # bound the exponentially small term in reflection on the real b interval
    bmax=domain.upper()
    height=-sign*g.ball().imag/bmax-abs(z.ball().imag)
    assert height>1 and -sign*g.ball().imag>bmax
    tiny=(-2*R.pi()*height).exp()
    n=6
    W=g+(R(n)+R(1)/2)*b
    x=b/W
    v=z*x
    q=v.norm()
    assert q<1
    sq=v*v
    A=const(1)
    H=const(0)
    power=const(1)
    for j in range(1,9):
        power=power*sq
        A+=power/(2*j+1)
        H-=power/(2*j)
    A.err(q**18/(19*(1-q*q)))
    H.err(q**18/(18*(1-q*q)))
    assert W.ball().real>0
    L=2*z*((1-x/2)*A+(2*W).log()-1+H+sign*I*R.pi())
    for s in (1,-1):
        U=W+s*b*z
        assert U.ball().real>0
        y=b/U
        e=max(y.norm().upper(),(bmax*U.inv().norm()).upper())
        for j in range(1,7):
            L+=s*R.bernoulli(2*j)/(2*j*(2*j-1))*y**(2*j-1)
        L.err(2**7*abs(R.bernoulli(14))*e**13/(14*13))
    # undo shifts
    for j in range(n):
        U=g+(R(j)+R(1)/2)*b
        y=b*z/U
        assert y.norm()<1
        L+=(1-y).log()-(1+y).log()
    return L.exp()*const(1).err(2*tiny/(1-tiny))
def fixed(m,b,X,N=76,L=11):
    w,A,z=X
    par=coeff(m,b,w,A)
    t,d,p,u=par
    F,U,V,Tm=determinants(par,z,N,L)
    S=R(1)/2-I*(2*w-m*(1-b*b).sqrt())/b
    J=pair(t,z)*U*((d.log()+(-t).log())*2*z+(S+z).lgamma()-(S-z).lgamma()).exp()
    return [angle(m,w*(1-b*b).sqrt(),A),F,J-pair(t,-z)*V]

def certify(G,detail=False):
    # coordinates 1:3 are the scaled unknowns, 4 the parameter
    M0=M([[x.get(i) for i in range(1,4)] for x in G])
    J=M0.inv()
    sizes=[]
    for i in range(3):
        v=sum(J[i,k]*G[k] for k in range(3))-const(1,i+1)
        sizes.append(v.norm())
        if detail:print('bound',i,*[x.str(4) for x in (up(v.get()),up(v.get(4)),v.norm(2),v.norm(D+1))])
    return sizes
def chart(k,X,radii,bc,h,detail=False,N=88,L=12):
    m=seeds[k][0]
    w,A,z=[c+const(r,i+1) for i,(c,r) in enumerate(zip(X,radii))]
    b=bc+const(h,4)
    par=coeff(m,b,w,A)
    t,d,p,u=par
    assert w.ball().real>0 and w.ball().imag<0
    assert abs(z.ball().imag)>0
    # Imaginary part of b times the horizon exponent
    assert not (2*w.ball().real*(1+(bc+R(0,h)))-m*(1-(bc+R(0,h))*(bc+R(0,h))).sqrt()).contains(0)
    G=angular(m,w*(1-b*b).sqrt(),A)
    F,U,V,Tm=det(par,z,N,L)
    for a in Tm:assert lo(a.get())>a.norm(1)
    J=pair(t,z)*U*((-t).log()*2*z).exp()*ratio(m,b,w,z,bc+R(0,h))
    E=J-pair(t,-z)*V
    if detail:print('model errors',*[x.norm(D+1).str(4) for x in [G,F,E]])
    Q=certify([G,F,E],detail)
    # bound dG/dA and dF/dz at the root by Cauchy
    return Q,G,F
