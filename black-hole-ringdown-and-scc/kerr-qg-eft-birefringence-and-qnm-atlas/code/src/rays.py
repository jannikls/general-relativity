"""Independent off-equatorial test. Obtain Riemann from coordinate derivatives,
then parallel propagate both slots along a complex geodesic to measure D^2 C.
Also extract the contact term on flat-space on-shell circular waves."""
from verify import require
import beam as b
from beam import J,Q,I,y,x,mat,ind,pairs,biv,star,jet,contract,tr,constant,np,json
import itertools
def wedge(k,m):
    return np.array([k[i]*m[j]-k[j]*m[i] for i,j in pairs],object)
def conj(u):
    v=u.get()
    require(v[1]==v[2]==0, 'rays.py:11')
    return J(v[0])-I*(8*v[3])
def flat(t,signs):
    q=np.diag([J(-1),J(1),J(1),J(1)])
    Q2=biv(q,q)
    c=(1-t*t)/(1+t*t);s=2*t/(1+t*t)
    R=[]
    for (E,X,Z),eps in zip([(1,0,1),(1,0,-1),(-1,s,c),(-1,-s,-c)],signs):
        k=np.array([J(E),J(X),J(),J(Z)],object)
        m=np.array([J(),J(Z),I*eps*E,J(-X)],object)
        require(not k@q@k and not m@q@m and not k@q@m, 'rays.py:21')
        F=wedge(q@k,q@m)
        R.append(np.outer(F,F)*Q(1,2))
    M=[Q2@u for u in R];D=[star@u for u in R]
    A=B=C=J()
    for i,j,k,l in itertools.permutations(ind):
        d=4*tr(M[i],M[j]);e=4*tr(M[k],M[l]);f=4*tr(M[i],D[j]);g=4*tr(M[k],D[l])
        A+=d*e;B+=f*g;C+=d*g
    require(A, 'rays.py:29')
    return A,B,C
def ray(a0,r0,x0,alpha,beta):
    b.cap=4
    a=J(a0);r=r0+y;X=x0+x;u=1-X**2;A=r*r+a*a;D=A-2*r;S=A-a*a*u
    g=mat(4,4,lambda i,j:J());q=g.copy()
    g[0,0]=2*r/S-1;g[0,3]=g[3,0]=-2*r*a*u/S;g[3,3]=u*(A+2*r*a*a*u/S)
    g[1,1]=S/D;g[2,2]=S/u
    q[0,0]=-(A*A-a*a*D*u)/(S*D);q[0,3]=q[3,0]=-2*r*a/(S*D)
    q[3,3]=(D-a*a*u)/(S*D*u);q[1,1]=D/S;q[2,2]=u/S
    G,L=jet(g,[lambda f,i=i:f.d1(i) for i in ind])
    C=L+contract(G,q,G); Gamma=(q@G.reshape(4,16)).reshape(4,4,4)
    r,X,A,D,S,u=[p.const() for p in (r,X,A,D,S,u)]
    g=constant(g);q=constant(q)
    z=r-I*a*X;zb=conj(z)
    k0=np.array([A/D,J(1),J(),a/D],object)
    n=np.array([A,-D,J(),a],object)*(1/(2*S))
    h=np.array([I*a*u,J(),-u,I],object)*(1/zb)
    tm=J(alpha)+I*beta;tb=conj(tm)
    l=n*(2*u*tm*tb)
    k=k0+l+h*tb+np.array(list(map(conj,h)),object)*tm
    m=(k0-l-h*tb+np.array(list(map(conj,h)),object)*tm)*zb
    mb=np.array(list(map(conj,m)),object)
    E=-(g@k)[0];L=(g@k)[3];K=(L-a*E*u)**2/u+u*(g@k)[2]**2
    W=E*(r*r+2*a*a-a*a*X*X)-2*a*L
    require(not (k@g@k or m@g@m or k@g@m or (m@g@mb-2*K)) and K, 'rays.py:54')
    V=zb*(k[1]+I*a*k[2])
    # order two in the geodesic affine parameter, represented by y
    b.cap=2
    def pull(f,dr,dx):
        return sum((dr**i*dx**j*v for (i,j,t),v in f.d.items() if i+j<=2),J())
    def vec(v):return np.array(v,object)
    def rate(vel,w):
        return vec([-sum((vel[i]*w[j]*pull(Gamma[t,i,j],m[1]*y,m[2]*y) for i,j in itertools.product(ind,repeat=2)),J()) for t in ind])
    v=rate(m,m);w=rate(m,k)
    def integrate(c):return y*c.const()+y*y*c.get(1)/2
    def step(v):return vec(list(map(integrate,v)))
    m1=m+step(v);k1=k+step(w)
    m2=m+step(rate(m1,m1));k2=k+step(rate(m1,k1))
    dr=integrate(m1[1]);dx=integrate(m1[2])
    F=wedge(k2,m2)
    cur=mat(6,6,lambda i,j:pull(C[i,j],dr,dx))
    obs=F@cur@F
    h0,h1,h2=obs.const(),J(obs.get(1)),2*J(obs.get(2))
    require(not h0+6*K*K/z**5, 'rays.py:73')
    require(not h1-30*K*K*W/z**7, 'rays.py:74')
    H=h2/(4*K*K)+2*E*h1/(4*K*K)
    full=(7*W**2/z**2-2*E*W-V**2-K/zb)/z**7
    require(not H+15*full/2, 'rays.py:77')
    prod=V*conj(V)
    df=(7*prod*W/z**2-(E**2-K/z**3)*W-E*(prod+V**2))/(E*z**7)
    Z=((W/E)/z**2*(7-8/z-7/zb)-1+1/z)/z**7
    require(not full-K*Z-df, 'rays.py:81')
    # Raw quartic k^4 Hessian. For null TT waves the mixed delta C^2 and
    # delta(C*dual C) vanish. Check explicitly on two real screen polarizations.
    C0=constant(C);Q2=biv(q,q);R=Q2@C0;T=(star@C0)*(1/S)
    Y=wedge(g@k,g@m);P=np.outer(Y,Y)*Q(1,2)
    Pc=np.vectorize(conj,otypes=[object])(P)
    waves=[(P+Pc)*Q(1,2),(P-Pc)*(-I/2)]
    gradients=[]
    for f in waves:
        Jf=Q2@f;Df=(star@f)*(1/S)
        require(not (R@Jf@Jf).any(), 'rays.py:91')
        require(not tr(Jf,Jf) and not tr(Jf,Df), 'rays.py:92')
        for t in waves:
            require(not (Jf@Q2@t).any(), 'rays.py:94')
        gradients.append((8*tr(R,Jf),4*(tr(T,Jf)+tr(R,Df))))
    (a1,b1),(a2,b2)=gradients
    require(not (a1*b1+a2*b2), 'rays.py:97')
    require(not (a1*a1+a2*a2-b1*b1-b2*b2), 'rays.py:98')
    require(not (a1*a1+a2*a2-16*h0*conj(h0)), 'rays.py:99')
    require(not ((a1*a1+a2*a2)/(32*K*K)-18*K*K/S**5), 'rays.py:100')
    def show(f):return [str(f.get()[0]),str(8*f.get()[3])]
    return dict(a=str(a0),r=str(r0),x=str(x0),E=show(E)[0],K=show(K)[0],L=show(L)[0],D2=show(h2),reduced=show(K*Z),total_derivative=show(df))
if __name__=='__main__':
    vertices=[]
    for t in [Q(1,4),Q(1,2),Q(2,3),Q(3,5),Q(7,8)]:
        A,B,F=flat(t,[1,1,1,1]);U,V,H=flat(t,[1,1,-1,-1])
        require(not A+B and not U-V and not H, 'rays.py:107')
        require(not ((F/A)**2+1), 'rays.py:108')
        vertices.append([str(t)]+[str(z.get()) for z in [A,B,F,U,V,H]])
    rays=[]
    for j in range(65):
        rays.append(ray(Q(j,64),Q(21+(j*19)%28,10),Q((j*11)%19-9,10),Q(1+j%5,7),Q(2+j%7,11)))
    json.dump(dict(vertices=vertices,rays=rays),open('rays.json','w'),indent=2)
