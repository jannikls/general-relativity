from core import *
import itertools
def initialize(order):
    global K,B,blocks,pairs,unit
    K=order
    B=[t for k in range(K+1) for t in itertools.combinations_with_replacement(range(3),k)]
    blocks=[[i for i,t in enumerate(B) if len(t)==k] for k in range(K+1)]
    pairs=[[(i,j) for i,x in enumerate(B) for j,y in enumerate(B) if tuple(sorted(x+y))==t and x and y] for t in B]
    unit=[C(0)]*len(B)
initialize(3)

def norm(x):return sum(u.abs_upper() for u in x).upper()
def major(x):
    return [norm(x[t[0]:t[-1]+1]) for t in blocks]
def overflow(X,Y):
    return sum(X[i]*sum(Y[K+1-i:]) for i in range(1,K+1))
class M:
    def __init__(self,x,e=0):
        self.x=x
        self.e=R(e)
    def __add__(self,b):
        if isinstance(b,M):return M([u+v for u,v in zip(self.x,b.x)],(self.e+b.e).upper())
        return M([self.x[0]+b]+self.x[1:],self.e)
    __radd__=__add__
    def __neg__(self):return M([-u for u in self.x],self.e)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        x=self.x
        if not isinstance(b,M):return M([u*b for u in x],(self.e*abs(b)).upper())
        y=b.x
        X,Y=major(x),major(y)
        e=overflow(X,Y)+self.e*(sum(Y)+b.e)+sum(X)*b.e
        return M([x[0]*y[0]]+[x[i]*y[0]+x[0]*y[i]+sum(x[j]*y[k] for j,k in pairs[i]) for i in range(1,len(x))],e.upper())
    __rmul__=__mul__
    def __truediv__(self,b):
        x,y=self.x,b.x
        Y=major(y)
        lo=abs(y[0])-sum(Y[1:])-b.e
        assert lo>0
        z=[x[0]/y[0]]
        for i in range(1,len(x)):
            z.append((x[i]-z[0]*y[i]-sum(z[j]*y[k] for j,k in pairs[i]))/y[0])
        Z=major(z)
        e=(self.e+sum(Z)*b.e+overflow(Z,Y))/lo+sum(u.rad() for u in z)
        return M([u.mid() for u in z],e.upper())
    def error(self):return (norm(self.x[4:])+self.e).upper()
    def enclosure(self):return self.x[0]+box(norm(self.x[1:])+self.e)
def const(c,e=0):return M([C(c)]+unit[1:],e)

def data(X,V):
    w,A,a=[M([C(x),*map(C,v)]+unit[4:]) for x,v in zip(X,V)]
    # +/- half powers of 1-a^2
    b=X[2]
    t=C(V[2][0])
    ctx.cap=K+1
    aa=S([b,t])
    H=(1-aa*aa).sqrt()
    def power(f):
        x=unit.copy()
        for i in range(K+1):x[B.index((0,)*i)]=f[i]
        # binomial tail on absolute coefficients of (2bt + t^2)/(1-b^2)
        q=(2*abs(b)*abs(t)+abs(t)**2)/abs(1-b*b)
        assert q<1
        # coefficientwise domination by geometric
        d=2*abs(b)*abs(t)/abs(1-b*b)
        l=abs(t)**2/abs(1-b*b)
        u,v=R(0),R(1)
        for i in range(K):u,v=v,d*v+l*u
        return M(x,((d*v+l*(u+v))*abs(f[0])/(1-q)).upper())
    h=power(H)
    d=3-w*(2*I)-(w-a*sector[0]*R("0.5"))*power(1/H)*(2*I)
    p=w*h*I
    c=w*a
    Y=4-A-c*c+2*d*p-p*w*(4*I)-4*p+4*w*w+w*(10*I)
    D=d+1,d,4*p+w*(4*I)+6,Y+d*(1+w*(4*I))-w*(20*I),4*p,Y
    G=const(-8-2*sector[0]),const(-6-2*sector[0]),5-4*c,4-A-c*c-2*(sector[0]+1)*c,2*c,const(0)
    return D,G

def outer(D,N,J,m,e):
    # compressed disk steps
    x,y,z,v,r,t=[(a.x[0],(norm(a.x[1:])+a.e).upper()) for a in D]
    m,e=m.mid(),(m.rad()+e).upper()
    for i in range(N,J,-1):
        a,b,g=i*(i+x[0])+y[0],i*z[0]+v[0],i*r[0]+t[0]
        da,db,dg=i*x[1]+y[1],i*z[1]+v[1],i*r[1]+t[1]
        d=b+a*(m-2)
        lo=abs(d)-db-da*abs(m-2)-(abs(a)+da)*e
        assert lo>0
        u=-(g-b+a)/d
        e=(u.rad()+(dg+abs(u-1)*db+abs(1+u*(m-2))*da+abs(u)*(abs(a)+da)*e)/lo).upper()
        m=u.mid()
    return const(m,e)

def residual(D,N,j,M0,ang=False):
    x,y,z,v,r,t=D
    if not ang:z,v,r,t=z-2*x,v-2*y,r-z+x,t-v+y
    def terms(i):
        return x*i+y+(-2 if ang else 1)*i*i,z*i+v+(1 if ang else -2)*i*i,r*i+t+(0 if ang else i*i)
    L=const(0)
    for i in range(j):
        a,b,g=terms(i)
        L=-a/(b+g*L)
    for i in range(N,j,-1):
        a,b,g=terms(i)
        M0=-g/(b+a*M0)
    a,b,g=terms(j)
    return b+a*M0+g*L

def verify(X,V,N,j,J,detail=False,double=False):
    D,H=data(X,V)
    w,A,a=[x+box(sum(abs(u) for u in row)) for x,row in zip(X,V)]
    cd=[u.enclosure() for u in D]
    x,y,z,v,r,t=cd
    assert w.real>0 and w.imag<0 and (1-a*a).real>0
    assert not y.imag.contains(0) or not y.real.contains_integer() or y.real>0
    K0=100 if N in (350,701,1401,2801) else 44
    L=2*(1+2*abs(w*a))
    U=2+R(12)/K0+R(10)/K0**2
    assert abs(H[2].enclosure())+abs(H[3].enclosure())/K0+U*L<R(K0)/2
    G=residual(H,K0,0,const(0,(L/K0).upper()),True)
    q=((norm(G.x[:3])+G.error())/abs(G.x[3])).upper()
    if detail:print('angular',q.str(4))
    assert q<1
    m,e=tail((x,y,z-2*x,v-2*y,r-z+x,t-v+y),N,7 if N in (350,701,1401,2801) else 6,detail,cd)
    U=outer(D,N,J,m,e)
    if detail:print('outer',U.e.str(4))
    F=residual(D,J,j,U)
    Y=F-G*(F.x[3]/G.x[3])
    Q=((norm(Y.x[:2])+abs(Y.x[3])+Y.error())/abs(Y.x[2])).upper()
    if detail:print('radial',Q.str(5),'tail',Y.e.str(5))
    if double:
        i=B.index((1,1))
        Q=((norm(Y.x[:i]+Y.x[i+1:])+Y.e)/abs(Y.x[i])).upper()
        if detail:print("double",Q.str(5))
    assert Q<1
    if sector[0]==2 and j==5 and N>9000:assert abs(Y.x[2])*(1-Q)>R("1e-5")
    return Q,q
def setup(data):
    a,h,w,A,p,q,g,r,t=data
    X=w,A,C(a)
    return X,[(p*h,C(r),C(0)),(q*h,g*r,C(t)),(C(h),C(0),C(0))]
