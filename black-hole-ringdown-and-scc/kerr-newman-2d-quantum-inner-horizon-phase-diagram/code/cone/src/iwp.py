"""Independent nonlinear IWP curvature with multivariate Taylor arithmetic.
Coordinates t,rho,c=cos(theta),phi. acb rectangular balls, never recentered."""
from itertools import product,combinations
from flint import acb as C, arb as R, ctx

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

R4=range(4)
O=(0,0,0,0)
class J:
    def __init__(self,x=0):
        self.v=x if isinstance(x,dict) else (x.v if isinstance(x,J) else {O:C(x)})
    def at(self,e=0,a=0):
        return self.v.get((0,0,e,a),C(0))
    def __neg__(self):return J({k:-u for k,u in self.v.items()})
    def __add__(self,b):
        d=self.v.copy()
        for k,t in J(b).v.items():d[k]=d.get(k,0)+t
        return J(d)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        d={}
        for (i,j,k,l),u in self.v.items():
            for (p,q,r,s),v in J(b).v.items():
                if i+j+p+q<=2 and k+r<=1 and l+s<=1:
                    t=i+p,j+q,k+r,l+s
                    d[t]=d.get(t,0)+u*v
        return J(d)
    __rmul__=__mul__
    def inv(self):
        a=1/self.at()
        z=J({k:-v*a for k,v in self.v.items() if k!=O})
        y=J(1)
        for _ in range(4):y=1+z*y
        return y*a
    def __truediv__(self,b):return self*J(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def D(self,n):
        if n not in (1,2):return J({})
        d={}
        for k,u in self.v.items():
            t=list(k)
            if t[n-1]:
                t[n-1]-=1
                d[tuple(t)]=u*k[n-1]
        return J(d)
    def val(self):
        return J({k:v for k,v in self.v.items() if k[:2]==(0,0)})
    def cj(self):return J({k:v.conjugate() for k,v in self.v.items()})
def matrix():return [[J({}) for _ in R4] for _ in R4]
def test(rad,ang,dual):
    p0=R(rad);theta=R(ang);c0=theta.cos();s0=theta.sin()
    p=J(p0)+J({(1,0,0,0):C(1)})
    c=J(c0)+J({(0,1,0,0):C(1)})
    if dual:
        e=J({(0,0,1,0):C(1)})
        a=J({(0,0,0,1):C(1)})
    else:
        e=J(R('0.047'));a=J(R('0.013'))
    u=1+1/p+e*p*c
    v=a*(e/p-c/(p*p))
    H=u*u+v*v
    L=p*p*(1-c*c)
    W=a*(1-c*c)*(2/p+1/(p*p)+2*e*c-2*e*e*p)
    g=matrix();gi=matrix()
    g[0][0]=-1/H;g[0][3]=g[3][0]=-W/H;g[3][3]=H*L-W*W/H
    g[1][1]=H;g[2][2]=H*p*p/(1-c*c)
    gi[0][0]=-H+W*W/(H*L);gi[0][3]=gi[3][0]=-W/(H*L);gi[3][3]=1/(H*L)
    gi[1][1]=1/H;gi[2][2]=1/g[2][2]
    # F = (dt + W dphi) wedge d Re(1/V) + H *_flat d Im(1/V)
    E=u/H;B=-v/H;F=matrix()
    for i in [1,2]:
        F[0][i]=E.D(i)
        F[i][3]=-W*E.D(i)+(H*(1-c*c)*B.D(2) if i==1 else -H*p*p*B.D(1))
        F[i][0]=-F[0][i];F[3][i]=-F[i][3]
    checks={}
    def zero(name,z):
        for v in J(z).val().v.values():
            require(v.contains(0) and abs(v)<R('1e-36'),(name,rad,ang,dual,v))
            checks[name]=max(checks.get(name,0.),float(abs(v).upper()))
    for i,j,k in combinations(R4,3):
        zero('dF',F[i][j].D(k)+F[j][k].D(i)+F[k][i].D(j))
    Fu=[[sum(gi[i][k]*gi[j][l]*F[k][l] for k,l in product(R4,repeat=2)) for j in R4] for i in R4]
    for j in R4:zero('divF',sum((H*p*p*Fu[i][j]).D(i) for i in (1,2)))
    # Christoffels with one coordinate derivative remaining
    G={}
    for i,j,k in product(R4,repeat=3):
        G[i,j,k]=sum(gi[i][l]*(g[l][j].D(k)+g[l][k].D(j)-g[j][k].D(l)) for l in R4)/2
    g=[[x.val() for x in row] for row in g]
    gi=[[x.val() for x in row] for row in gi]
    gamma={t:x.val() for t,x in G.items()}
    Ru={}
    for i,j,k,l in product(R4,repeat=4):
        Ru[i,j,k,l]=(G[i,j,l].D(k)-G[i,j,k].D(l)).val()+sum(
            gamma[i,k,h]*gamma[h,l,j]-gamma[i,l,h]*gamma[h,k,j] for h in R4)
    Ric=[[sum(Ru[i,j,i,l] for i in R4) for l in R4] for j in R4]
    scalar=sum(gi[i][j]*Ric[i][j] for i,j in product(R4,repeat=2))
    zero('trace',scalar)
    Fsq=sum(F[i][j].val()*Fu[i][j].val() for i,j in product(R4,repeat=2))
    for i,j in product(R4,repeat=2):
        Q=sum(F[i][k].val()*gi[k][l]*F[j][l].val() for k,l in product(R4,repeat=2))
        zero('Einstein',Ric[i][j]-2*Q+g[i][j]*Fsq/2)
    print('jets' if dual else 'finite',rad,ang,'max abs upper (display rounded)',{k:'%.2g'%v for k,v in checks.items()})
    if not dual:return
    # KN frame through a^1, adjusted by the symmetric inverse square root in epsilon.
    p=J(p0);c=J(c0);s=J(s0);r=1+p;ii=J(C(0,1));q=J(R(2).sqrt());z=J({})
    D=p*p
    ell=[r*r/D,J(1),z,a/D]
    n=[J(1)/2,-D/(2*r*r),z,a/(2*r*r)]
    m=[x/(q*(r+ii*a*c)) for x in [ii*a*s,z,-s,ii/s]]
    frame=[ell,n,m,[x.cj() for x in m]]
    def dot(X,Y,T=g):
        return sum(X[i]*T[i][j]*Y[j] for i,j in product(R4,repeat=2))
    def eta(i,j):return (-1 if i<2 else 1) if i^1==j else 0
    gram=[[dot(x,y)-eta(i,j) for j,y in enumerate(frame)] for i,x in enumerate(frame)]
    for row in gram:
        for x in row:
            zero('seed',J(x.at()));zero('seed',J(x.at(0,1)))
    frame=[[v[t]-sum(gram[i][k]*eta(k,k^1)*frame[k^1][t] for k in R4)/2 for t in R4] for i,v in enumerate(frame)]
    for i,j in product(R4,repeat=2):zero('gram',dot(frame[i],frame[j])-eta(i,j))
    l,n,m,mb=frame
    def Weyl(A,B,D,E):
        av=[sum(A[i]*g[i][h] for i in R4) for h in R4]
        ri=sum(av[i]*B[j]*D[k]*E[h]*Ru[i,j,k,h] for i,j,k,h in product(R4,repeat=4))
        return ri-(dot(A,D)*dot(B,E,Ric)-dot(A,E)*dot(B,D,Ric)-dot(B,D)*dot(A,E,Ric)+dot(B,E)*dot(A,D,Ric))/2+scalar*(dot(A,D)*dot(B,E)-dot(A,E)*dot(B,D))/6
    P0=Weyl(l,m,l,m);P1=Weyl(l,n,l,m);P2=Weyl(l,m,mb,n)
    f01=dot(l,m,Ric)/2;f11=(dot(l,n,Ric)+dot(m,mb,Ric))/4
    zero('Psi0',P0)
    zero('RN',J(P2.at())*r*r*r*r+p)
    zero('RN',J(f11.at())*r*r*r*r-J(1)/2)
    obs=D*(r-ii*a*c)*(P1-3*P2*f01/(2*f11))
    zero('dipole',J(obs.at(1,0))+3*p*p*p*s/(r*q))
    zero('background',J(obs.at()));zero('background',J(obs.at(0,1)))
    ratio=obs.at(1,1)/obs.at(1,0);target=C(0,c0/(p0*(1+p0)))
    zero('mix',J(ratio-target))
    require(abs(ratio+target)>R('0.1'))
    bound=abs(ratio-target).upper()
    require(bound<R("1.74e-71"))
    print("absolute bound",bound.str(18))
    print('B_e',obs.at(1,0).str(42),'ratio',ratio.str(55),'predicted',target.str(55),'difference', (ratio-target).str(5))
if __name__=='__main__':
    for bits in (256,512):
        ctx.prec=bits;ctx.threads=1
        print('IWP precision',bits)
        for pt in [('0.7','0.9'),('2.3','2.1'),('0.05','0.4')]:
            for dual in (False,True):test(*pt,dual)
        print('PASS IWP',bits)
