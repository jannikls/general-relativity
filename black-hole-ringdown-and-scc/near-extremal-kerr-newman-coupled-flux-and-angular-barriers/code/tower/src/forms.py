"""Finite compression diagnostics. All positive pivots by complex ball arithmetic."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from flint import ctx,arb,acb,acb_mat,fmpq
import sys
ctx.threads=1
ctx.prec=int(sys.argv[1])
I=acb(0,1)
def f(x,y=1):return arb(fmpq(x,y))
def eye(n):
    E=acb_mat(n,n)
    for i in range(n):E[i,i]=1
    return E
def block(a,b,c,d):
    M=acb_mat(a.nrows()+c.nrows(),a.ncols()+b.ncols())
    for B,r,s in [(a,0,0),(b,0,a.ncols()),(c,a.nrows(),0),(d,a.nrows(),a.ncols())]:
        for i in range(B.nrows()):
            for j in range(B.ncols()):
                M[i+r,j+s]=B[i,j]
    return M
def adj(x):return x.conjugate().transpose()
def sym(x):return f(1,2)*(x+adj(x))
def pivots(H):
    n=H.nrows()
    M=[[H[i,j] for j in range(i+1)] for i in range(n)]
    least=arb('1e100')
    for k in range(n):
        p=M[k][k].real
        if p<0:return p
        assert p>0
        least=min(least,p.lower())
        for i in range(k+1,n):
            c=M[i][k]/p
            for j in range(k+1,i+1):
                M[i][j]-=c*M[j][k].conjugate()
    return least
def jac(m,L,s):
    A=acb_mat(len(L),len(L))
    for j,l in enumerate(L):
        A[j,j]=f(-m*s,l*(l+1))
        if j:
            A[j-1,j]=A[j,j-1]=f((l*l-m*m)*(l*l-s*s),l*l*(4*l*l-1)).sqrt()
    return A
def test(m,hi,d,al,x,z,vertical):
    a=al*d
    b=1-d*d-a*a
    Q=b.sqrt()
    s=lambda l:(9+4*b*(l-1)*(l+2)).sqrt()
    L1,L2=[range(max(abs(m),i),hi+1) for i in (1,2)]
    n,l=len(L1),len(L2)
    X,Y=jac(m,L1,1),jac(m,L2,2)
    L=acb_mat(n,l)
    G=acb_mat(n+l,n+l)
    for j,k in enumerate(L1):
        if k==1:G[l,j]=1;continue
        i=L2.index(k)
        lam=f((k-1)*(k+2)).sqrt()
        L[j,i]=lam
        G[i,j]=lam/s(k)
        G[i,n+i]=G[l+j,j]=3/s(k)
        G[l+j,n+i]=-4*b*lam/s(k)
    S=X*L-L*Y
    E,F=eye(n),eye(l)
    # Compression of sin²+cos².
    defect=arb(0)
    for M in (S*adj(S)+X*X-E,adj(S)*S+Y*Y-F):
        for i in range(M.nrows()):
            for j in range(M.ncols()):
                if i==j==M.nrows()-1:defect=max(defect,abs(M[i,j]).upper())
                else: assert abs(M[i,j])<arb('1e-50')
    if vertical:
        r=1+I*x
        t=1/(1+x*x)
        D=x*x+d*d
    else:
        r=1+d*x
        t=1/r
        D=(r-1)**2-d*d
    p=b*t
    q=s(max(2,abs(m)))
    h=q+3-8*p
    k=(q-3+4*p)/(4*b)
    mu=h*k
    h=min(h,q-3+8*p)
    k=min(k,(q+3-4*p)/(4*b))
    if abs(m)<2:
        mu=min(mu,2*t*(6-4*p))
        h=min(h,8*p)
        k=min(k,(6-4*p)/(4*b))
    if vertical:
        w=z
        phase=3*t+2*abs(w)*x/D
        # subtract the real trace exactly
        trace=4*I*w*x/D
        rot=I
        u=1+a
    else:
        K=z*(mu*D).sqrt()
        w=(K+a*m)/(r*r+a*a)
        phase=abs(K)/D
        trace=2*I*K/D
        rot=acb(1)
        u=arb(1)
    R=abs(r)
    tau=a*(abs(w)+3*u/R)
    eps=u*u*max((2*Q*tau+40*b*a/R**2+3*a/R)/h,(tau/(2*Q)+5*a/R**2+3*a/R)/k)
    assert eps<(arb('.137') if vertical else arb('.275') if abs(m)<3 else arb('.142'))
    P=(r*E-I*a*X).inv();T=(r*F-I*a*Y).inv()
    J=(r*E+I*a*X).inv();B=(r*F+I*a*Y).inv()
    W=a*w*E+3*I*a*P
    V=a*w*F+3*I*a*T
    M=block(adj(L)-adj(S)*W,6*F-4*b*(B+r*B*B),4*r*P*P-2*P,S*V-L)
    N=block(L-S*V,6*E-8*b*J+4*b*r*J*J,2*r*T*T-T,adj(S)*W-adj(L))
    O=acb_mat(l,n)
    U=3*rot*block(T,O,adj(O),P)
    Z=-3*rot*block(P,adj(O),O,T)
    A=sym(G*N)
    C=sym(adj(M)*G)
    mixed=D.sqrt()*(adj(U)*G-G*(-trace)+G*Z)
    def check(rate):
        def one(sign):
            cross=f(1,2)*mixed-sign*rate*G
            return pivots(block(A,cross,adj(cross),C))
        return min(one(-1),one(1))
    v=(1-eps)**2*mu-D*phase**2
    assert v>0
    exact=check(v.sqrt())
    assert exact>0
    inflated=check(f(103,100)*(mu-D*phase**2).sqrt())
    return exact, inflated,defect
print('bits',ctx.prec)
for mode in ('high','low','line'):
    worst=arb('1e9')
    neg=0
    edge=arb(0)
    count={'low':30,'high':40,'line':48}[mode]
    for j in range(count):
        m=[0,1,-1,2,-2][j%5] if mode=='low' else [3,-3,4,-5,8,20][j%6]
        d=[f(1,200),f(1,500),f(1,10000)][(j//2)%3]
        al=[f(107,100),f(1),f(17,20)][(j//3)%3]
        if mode=='line':
            x=[f(0),f(1,10**5),d,f(1,3),f(2,3),f(1),f(10),f(10**4)][j//6]
            z=f((-1)**j,2)
        else:
            x=(30 if mode=='low' else 1)+[f(0) if mode=='low' else f(1,10**5),f(1),f(60),f(1000),f(10**6)][(j//(5 if mode=='low' else 6))%5]
            z=f((-1)**j*(j%4),5)
        v,w,defect=test(m,max(abs(m),1)+4,d,al,x,z,mode=='line')
        worst=min(worst,v)
        neg+=int(w<0)
        edge=max(edge,defect)
    print(mode,'count',count,'two signs min pivot',worst.str(10),'negative at 1.03 unperturbed',neg,'edge max',edge.str(9))
    assert neg>0
print('forms PASS')
