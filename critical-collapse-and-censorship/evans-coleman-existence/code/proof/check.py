"""Proof by interval residuals on a supplied rational polynomial centre.
Run with 'integer', or on a numerical host with 256 or 512.
"""
import sys
from pathlib import Path
from decimal import getcontext
getcontext().prec=140
assert __debug__
backend=sys.argv[1]
if backend=='integer':
    from dyadic import B,P,Mat,divide
else:
    assert backend in ('256','512')
    from flint import arb as B,arb_poly as P,arb_mat as Mat,arb_series as S,ctx
    ctx.prec=int(backend)
    def divide(a,b,n):
        ctx.cap=n+1
        return P((S(a.coeffs())/S(b.coeffs())).coeffs())
q=B(1)/3
def norm(p):
    return sum(map(abs,p.coeffs()),B(0)).upper()
class Tail:
    # polynomial through order N plus an l1 bound on all higher coefficients
    def __init__(self,p,e=0):
        self.p=p if isinstance(p,P) else P([p])
        self.e=B(e)
    def __neg__(self):return Tail(-self.p,self.e)
    def __add__(a,b):
        if isinstance(b,Tail):return Tail(a.p+b.p,a.e+b.e)
        if not isinstance(b,(int,B)):return NotImplemented
        return Tail(a.p+b,a.e)
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,Tail):
            if isinstance(b,(int,B)):return Tail(a.p*b,a.e*abs(b))
            return NotImplemented
        p=a.p*b.p
        return Tail(p.truncate(N+1),norm(p.right_shift(N+1))+a.e*(norm(b.p)+b.e)+norm(a.p)*b.e)
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,Tail):return a*(B(1)/b)
        gap=abs(b.p[0])-norm(b.p.right_shift(1))-b.e
        if not gap>0: raise ValueError(('denominator',gap.str(6)))
        q=divide(a.p,b.p,N)
        return Tail(q,(a.e+norm((q*b.p).right_shift(N+1))+norm(q)*b.e)/gap)
    def __rtruediv__(a,b):return Tail(b)/a
    def __pow__(a,n):
        return Tail(1) if n==0 else a if n==1 else (a*a)**(n//2)*(a if n%2 else 1)


def residual(x,h,k,Y):
    u=P([0,1])
    t=x+h*u
    a,n=Y
    da,dn=[u*y.derivative() for y in Y]
    g=1+q
    L=g*(1-a+(1-q)*t*n)-2*(1+q*a)
    A=(1-a)*(g*(1+q*a)*t*n-((3*q+1)*a+2))
    F=-(n*n*t*(a*q*g*(t-1)+q*q*(1-3*t)+q*(t-1)+4*t-2)
        +n*(a*(3*q+1-(13*q+3)*t)+(2*q-8)*t+2)+2*(3*q+1)*a+4)
    d=1 if k=='c' else t
    b=1 if k=='c' else h*u
    r=2*L*d*da-b*A
    s=2*L*t*dn-F if k=='s' else 2*L*d*(t-1)*dn-b*F
    return max(norm(r),norm(s))

m=32
N=m
def jac(x,h,k,q,Y,tol):
    # Mean value Jacobian of normalized Euler RHS on entire Wiener tube
    def inflate(p):
        return Tail(P([p[i]+B(0,tol) for i in range(m+1)]),norm(p.right_shift(m+1))+tol)
    a,n=map(inflate,Y)
    t=Tail(P([x,h]));u=Tail(P([0,h]))
    g=1+q
    L=g*(1-a+(1-q)*t*n)-2*(1+q*a)
    ia=-g-2*q;ib=g*(1-q)*t
    V=g*(1+q*a)*t*n-((3*q+1)*a+2)
    A=(1-a)*V
    Aa=(1-a)*(g*q*t*n-3*q-1)-V
    An=(1-a)*g*(1+q*a)*t
    v=t*(a*q*g*(t-1)+q*q*(1-3*t)+q*(t-1)+4*t-2)
    w=a*(3*q+1-(13*q+3)*t)+(2*q-8)*t+2
    F=-(n*n*v+n*w+2*(3*q+1)*a+4)
    Fa=-(n*n*t*q*g*(t-1)+n*(3*q+1-(13*q+3)*t)+2*(3*q+1))
    Fn=-(2*n*v+w)
    d=(1 if k=='c' else u/t)/(2*L)
    r=1/(2*L*t) if k=='s' else d/(t-1)
    G=[[d*(Aa-A*ia/L),d*(An-A*ib/L)],[r*(Fa-F*ia/L),r*(Fn-F*ib/L)]]
    mag=lambda a:norm(a.p)+a.e
    div=1/(2*L) if k=='c' else 1/(2*L*t)
    return G,max(mag(div).upper(),mag(div if k=='s' else div/(t-1)).upper())
def advance(G,initial,res,step):
    # Homogeneous transfer (col 0), additive errors (col 1).
    A=[Mat([[w.p[i] for w in row] for row in G]) for i in range(m+1)]
    eye=Mat([[1,0],[0,1]])
    E=[Mat([[1,0,0],[0,1,0]])]
    b=Mat([[0,0,B(0,res)],[0,0,B(0,res)]])
    for j in range(1,m+1):
        v=b
        for i in range(j):v=v+A[j-i]*E[i]
        W=j*eye-A[0]
        inv=Mat([[W[1,1],-W[0,1]],[-W[1,0],W[0,0]]])/(W[0,0]*W[1,1]-W[0,1]*W[1,0])
        E.append(inv*v)
    g=max(sum((norm(w.p)+w.e)*b for w,b in zip(row,(1,8))).upper()/a for row,a in zip(G,(1,8)))
    assert g<m+1,(g,[[float(norm(w.p)+w.e) for w in row] for row in G])
    end=[];bounds=[]
    for j in range(3):
        p=[P([z[i,j] for z in E]) for i in range(2)]
        tail=max((norm(sum(w.p*z for w,z in zip(row,p)).right_shift(m+1))+sum(w.e*norm(z) for w,z in zip(row,p))).upper() for row in G)
        e=8*(tail+int(j==2)*res)/(m+1-g)
        end.append([v(step)+B(0,e*(step)**(m+1)) for v in p])
        bounds.append(max(map(norm,p))+e)
    X=Mat(initial.tolist()+[[0,1]])
    return Mat(end).transpose()*X,[sum(bounds[i]*abs(X[i,j]) for i in range(3)) for j in range(2)],g/(m+1)

def roots(a):
    b=-(8+8*a)/3
    c=2*a+2
    z=(b*b-4*(1-q*q)*c).sqrt()
    return [(-b+i*z)/(2*(1-q*q)) for i in [-1,1]]

def geometry(x,h,Y,tol,sonic_side,step):
    global N
    N=162
    def inflate(p):
        return Tail(P([p[i]+B(0,tol) for i in range(N+1)]),norm(p.right_shift(N+1))+tol)
    a,n=map(inflate,Y)
    t=Tail(P([x,h]))
    l=1-a+(1-q)*t*n-2*(1+q*a)/(1+q)
    # logarithmic derivative of y/t in the polar time gauge
    if sonic_side:
        f=(1-l)/t
    elif x>0:
        f=(1-l)/t
    else:
        z=1-l
        assert abs(z.p[0])<tol*10
        # exact central value l=1. The old tail can now reach index N.
        f=Tail(z.p.right_shift(1)+P([0]*N+[B(0,z.e)]),z.e)/h
    g=(f+q*a*(1-a)/(1-q*t*a))/l
    integral=sum((g.p[i]*step**(i+1)/(i+1) for i in range(N+1)),B(0))
    N=m
    return h*(integral+B(0,g.e*step**(163+1)/164))

def positive(x,h,Y,tol,step):
    # Cover the real segments. Evaluating with interval Horner also covers joins.
    g=1+q
    for j in range(16):
        w=step*(2*j+1+B(0,1))/32
        t=x+h*w
        a,n=[p(w)+B(0,tol) for p in Y]
        d=1-a
        l=d+(1-q)*t*n-2*(1+q*a)/g
        H=(1+q*a)/d
        rho=d*(2*(1+q*a)/g-(t-1)*n)/g
        Z=1+q*t*(2*rho*H-a*a)
        assert all(z>0 for z in [d,l,H,rho,Z,1-q*t*a*a,1-q*t*a]),(x,j)
        if not (a>0 or a<0):
            assert d*((1+q*a)*t*n-3*(a+1)/2)>0

def check():
    fast=backend=='256'
    tol=B('1e-46' if fast else '1e-72')
    free=B('1e-52' if fast else '1e-76')
    ends=[]
    integrals=[]
    path=[0,2,3,4,5,7,10,14,20,28,40,52,64],[128,112,105,95,82,64],[128,144,151,161,175,195,222,260,300,340,370,392]
    data=iter(Path(__file__).with_name('fields').read_text().splitlines())
    ip=0
    for chain,X in enumerate(path):
        integ=B(0)
        for j,(lo,hi) in enumerate(zip(X,X[1:])):
            assert list(map(int,next(data).split()))==[lo*4,(hi-lo)*5]
            k='' if j else ('s' if chain else 'c')
            x=B(lo)/128
            scale=B(6)/5 if ip>=24 else B(1)
            step=B(4)/5/scale
            h=B(hi-lo)*5/512*scale
            Y=[]
            for _ in range(2):
                v=next(data).split()
                assert len(v)==261
                Y.append(P([B(s)*scale**i for i,s in enumerate(v)]))
            a,n=[p[0] for p in Y]
            if k=='c':
                assert abs(a+1)<tol
                n0=n
                V=Mat([[0,-1-a],[1,0]])
            elif k=='s':
                if chain==1:a1=a
                A=a1+B(0,free)
                small,T=roots(A)
                assert abs(T-n)<tol and small<2 and T>2
                diff=2*(1-q*q)*T-(8+8*A)/3
                assert diff>1
                V=Mat([[1,a1-a],[((5*q+1)*T-3*q-1)/diff,roots(a1)[1]-n]])
                if chain==1:
                    def speed(n):return 1-A+(1-q)*n-2*(1+q*A)/(1+q)
                    assert speed(small)<0 and speed(T)>0
                    print('roots',small.str(14),T.str(14),'speeds',speed(small).str(10),speed(T).str(10))
            else:
                V=V+Mat([[0,yy-pp[0]] for yy,pp in zip(y,Y)])
            res=residual(x,h,k,Y)
            G,f=jac(x,h,k,q,Y,tol)
            V,b,rate=advance(G,V,f*res,step)
            size=(b[0]*free+b[1]).upper()
            print('disk',ip,'defect',res.str(6),'rate',rate.str(6),'image',size.str(6),flush=True)
            assert size<tol/2 and rate<B('0.4')
            positive(x,h,Y,tol,step)
            if ip==27:
                from exterior import exterior
                exterior(B,[x,a+B(0,tol),n+B(0,tol)])
            if chain<2:integ+=geometry(x,h,Y,tol,chain,step)
            y=[p(step) for p in Y]
            ip+=1
        ends.append((V,y))
        integrals.append(integ)
    assert ip==28 and next(data,None) is None
    (c,v),(s,w)=ends[:2]
    J=Mat([[c[i,0],-s[i,0]] for i in range(2)])
    b=Mat([[c[i,1]-s[i,1]+v[i]-w[i]] for i in range(2)])
    # Constant inverse of a rational matrix, used throughout the data box.
    A=Mat([[B(str(round(float(J[i,j]),9))) for j in range(2)] for i in range(2)])
    det=A[0,0]*A[1,1]-A[0,1]*A[1,0]
    R=Mat([[A[1,1],-A[0,1]],[-A[1,0],A[0,0]]])/det
    C=Mat([[1,0],[0,1]])-R*J
    z=max(sum(abs(x) for x in row).upper() for row in C.tolist())
    y=max(abs(x).upper() for x in (R*b).entries())
    print('preconditioner input',*[x.str(12) for x in A.entries()])
    print('matching Z',z.str(7),'Y/r',(y/free).str(7))
    assert z<B('1e-5') and y<free/10 and y+z*free<free
    D=3*(1+n0+B(0,free))/4
    ys=4*q*(integrals[0]-integrals[1]).exp()
    assert abs(D-B('17.80264655551128703823443211355137128606'))<B('1e-38')
    assert abs(ys-B('0.65394548091315959701876384239318305568'))<B('1e-38')
    print('D',D.str(45),'ys',ys.str(45),'sonic a',(a1+B(0,free)).str(45))
    print('PASS background',backend)
if __name__=='__main__':check()
