"""Raw local second variation, independent of the covariant IBP argument.
All operations, including the saddle moments, take place in characteristic zero.
Coordinates t,r,x,phi. y=r-s^2, x=cos(theta), e=1/m."""
from verify import require
from flint import fmpq as Q,fmpq_poly as F
import numpy as np
from itertools import combinations
import json,time,sys,resource
mod=F([16,0,-4,0,1])
def red(v):return v%mod if v.degree()>=4 else v
def inv(v):
    g,h,_=v.xgcd(mod)
    require(g.degree()==0, 'beam.py:12')
    return h/g[0]
# Taylor algebra. Derivatives of waves enter only as e*d.
cap=5
def weight(p):return p[0]+p[1]+2*p[2]
class J:
    def __init__(s,a=0):
        s.d=a if type(a)==dict else {(0,0,0):a if type(a)==F else F([a])} if a else {}
    def get(s,i=0,j=0,k=0):return s.d.get((i,j,k),F())
    def __bool__(s):return bool(s.d)
    def __add__(s,v):
        if not isinstance(v,J):v=J(v)
        d=s.d.copy()
        for p,a in v.d.items():
            w=d[p]+a if p in d else a
            if w:d[p]=w
            elif p in d:del d[p]
        return J(d)
    __radd__=__add__
    def __neg__(s):return J({p:-a for p,a in s.d.items()})
    def __sub__(s,v):return s+(-v)
    def __rsub__(s,v):return -s+v
    def __mul__(s,v):
        if not isinstance(v,J):v=J(v)
        d={}
        for (i,j,k),a in s.d.items():
            m=cap-i-j-2*k
            for (p,q,t),b in v.d.items():
                if p+q+2*t<=m:
                    h=(i+p,j+q,k+t);w=a*b
                    d[h]=d[h]+w if h in d else w
        return J({p:b for p,a in d.items() if (b:=red(a))})
    __rmul__=__mul__
    def __pow__(s,n):
        if n<0:
            c=J(inv(s.get()));v=1-s*c
            t=J(1)
            for _ in range(cap):t=1+t*v
            return (t*c)**(-n)
        if n==0:return J(1)
        if n==1:return s
        h=s**(n//2)
        return h*h if n%2==0 else h*h*s
    def __truediv__(s,v):return s*(v if type(v)==J else J(v))**-1
    def __rtruediv__(s,v):return (s**-1)*v
    def d1(s,t):
        if t==1:return J({(i-1,j,k):v*i for (i,j,k),v in s.d.items() if i})
        if t==2:return J({(i,j-1,k):v*j for (i,j,k),v in s.d.items() if j})
        return J()
    def flip(s):return J({(i,j,k):v*(-1)**j for (i,j,k),v in s.d.items()})
    def const(s):return J(s.get())
    def __repr__(s):return str(s.d)
y,x,e=[J({p:F([1])}) for p in [(1,0,0),(0,1,0),(0,0,1)]]
I=J(F([0,0,0,Q(1,8)]));rt=J(F([0,1]))-I
require(not (I*I+1) and not (rt*rt-3), 'beam.py:66')
ind=range(4);pairs=list(combinations(ind,2))
def mat(n,m,f):return np.array([[f(i,j) for j in range(m)] for i in range(n)],object)
def biv(g,h):
    return mat(6,6,lambda i,j:g[pairs[i][0],pairs[j][0]]*h[pairs[i][1],pairs[j][1]]-g[pairs[i][0],pairs[j][1]]*h[pairs[i][1],pairs[j][0]])
def tr(a,b):return (a*b.T).sum()
star=mat(6,6,lambda i,j:J([1,-1,1,1,-1,1][i]) if i+j==5 else J())
constant=np.vectorize(lambda u:u.const(),otypes=[object])
def recurrence(s,a,r,D,U):
    global cap
    cap=5
    w=1/(a+s**3);A=J(1)
    p=I*rt*s*s*w/D.const()*y;h=-rt*s*s*w*x
    def eq(rad):
        if rad:
            K=(r*r+a*a)*w-a
            return D*(p*p+e*p.d1(1))-e*2*(r-1)*p+(K*K+4*I*e*(r-1)*K)/D-8*I*w*r*e-A-(a*w)**2+2*a*w
        return U*(h*h+e*h.d1(2))-e*2*x*h+(a*w*x)**2+4*a*w*x*e+A-2*e**2-(1-2*x*e)**2/U
    # triangular system in the transverse degree. At degree 0 impose regularity.
    for n in range(2,6):
        for rad in [False,True]:
            for k in range(n//2+1):
                j=n-2*k;poly=y if rad else x
                coeff=lambda z:J(z.get(j if rad else 0,0 if rad else j,k))
                err=coeff(eq(rad))
                if not err:continue
                if j:
                    slope=2*D.const()*J(p.get(1)) if rad else 2*J(h.get(0,1))
                    d=-err/slope*poly**(j-1)*e**k
                    if rad:p+=d
                    else:h+=d
                elif rad:
                    f=(s**4+a*a);dw=2*(f*w.const()-a)*f/D.const()-2*a*a*w.const()+2*a
                    w-=err/dw*e**k
                else:A-=err*e**k
                require(not coeff(eq(rad)), 'beam.py:101')
    require(not eq(True) and not eq(False), 'beam.py:102')
    cap=4
    return p*1,h*1,w
def moments(f,t):
    # <(e d + f) monomial>=0. Normalize <1>=1.
    z=y if t==1 else x;lead=J(f.get(2-t,t-1))
    other=f-z*lead
    H=[J(1)]+[J() for _ in range(4)]
    for _ in range(6):
        for n in range(1,5):
            term=(n-1)*e*H[n-2]
            for (i,j,k),v in other.d.items():
                if n-1+i+j<5:term+=H[n-1+i+j]*e**k*v
            H[n]=-term/lead
    return H
def saddle(f,Y,X):
    return sum((Y[i]*X[j]*e**k*b for (i,j,k),b in f.d.items()),J())
def jet(h,ops):
    d=np.empty((4,4,4),object)
    for i in ind:
        for j in ind:
            for k in ind:d[i,j,k]=ops[i](h[j,k])
    C=(d.transpose(1,0,2)+d.transpose(1,2,0)-d)*Q(1,2)
    def L(i,j,k,l):
        return (ops[k](d[j,i,l]-d[i,j,l])-ops[l](d[j,i,k]-d[i,j,k]))/2
    return C,mat(6,6,lambda i,j:L(*pairs[i],*pairs[j]))
def contract(A,H,C):
    # lower connection, inverse metric, lower connection
    L=A.reshape(4,16).T@H@C.reshape(4,16)
    def elt(i,j,k,l):return L[4*i+l,4*j+k]-L[4*i+k,4*j+l]
    return mat(6,6,lambda i,j:elt(*pairs[i],*pairs[j]))
def run(num,den):
    global cap
    s=J(Q(num,den));a=s*(3-s*s)/2;r=s*s+y;U=1-x*x;D=r*r-2*r+a*a
    p,h,w=recurrence(s,a,r,D,U)
    A=r*r+a*a;Z=r-I*a*x;T=r+I*a*x;S=Z*T
    sn=1-x*x/2-x**4/8
    g=mat(4,4,lambda i,j:J());q=g.copy()
    g[0,0]=2*r/S-1;g[0,3]=g[3,0]=-2*r*a*U/S;g[3,3]=U*(A+2*r*a*a*U/S)
    g[1,1]=S/D;g[2,2]=S/U
    q[0,0]=-(A*A-a*a*D*U)/(S*D);q[0,3]=q[3,0]=-2*r*a/(S*D)
    q[3,3]=(D-a*a*U)/(S*D*U);q[1,1]=D/S;q[2,2]=U/S
    require(not (g@q-np.eye(4,dtype=int)).any(), 'beam.py:144')
    # use exact type D decomposition in Carter coordinates for C0, and check its
    # constant term against the two-jet of the Boyer-Lindquist metric.
    G,L=jet(g,[lambda f,i=i:f.d1(i) for i in ind])
    Q0=biv(q,q)
    def two(lo,hi):return np.array([lo[i]*hi[j]-lo[j]*hi[i] for i,j in pairs],object)
    H=two([J(1),0,0,-a*U],[0,J(1),0,0]);B=two([a,0,0,-A],[0,0,J(1),0])
    def piece(z,b):
        V=H+b
        P=np.outer(V,V)
        return (-3*(P-star*((P*star).sum()/6))-biv(g,g))*((1/(2*z**3)))
    C=piece(Z,B*(-I))+piece(T,B*I)
    require(not any(weight(k)<=2 for t in (C-L-contract(G,q,G)).flat for k in t.d), 'beam.py:156')
    R=Q0@C;Rdual=(star@C)*(1/S)
    require(not (tr(R,R)-6*(Z**-6+T**-6)), 'beam.py:158')
    # IRG, coefficients of the wave after removing its scalar potential
    ell=[J(-1),S/D,J(),a*U];m=[-I*a*sn/T,J(),-Z/sn,I*A*sn/T]
    dr=lambda f:e*f.d1(1)+(p-I*(A*w-a)/D)*f
    dx=lambda f:((a*w*sn-1/sn-sn*h)*f-sn*e*f.d1(2))/T
    beta=e*x/(2*sn*T);pi=-I*e*a*sn/T**2;tau=-I*e*a*sn/S
    u=dx(J(1))+4*beta+3*tau;v=dr(J(1))-3*e/Z
    aa=-dx(u)-(2*beta+pi-tau)*u;bb=-dr(v)-e*v/Z
    ab=(dr(u)+e*(1/Z-1/T)*u+dx(v)+(4*beta-2*pi-tau)*v)/2
    H1=mat(4,4,lambda i,j:aa*ell[i]*ell[j]+bb*m[i]*m[j]+ab*(ell[i]*m[j]+m[i]*ell[j]))
    H2=mat(4,4,lambda i,j:H1[i,j]*(-1)**((i in [0,3])+(j in [0,3])))
    reflected=mat(4,4,lambda i,j:H1[i,j].flip()*(-1)**((i==2)+(j==2)))
    def field(H,sg,lx):
        require(not tr(q,H), 'beam.py:171')
        ops=[lambda f:-sg*I*w*f,lambda f:p*f+e*f.d1(1),lambda f:lx*f+e*f.d1(2),lambda f:sg*I*f]
        A,F=jet(H,ops);dg=-(q@H@q)
        F+= (contract(G,q,A)+contract(A,q,G))*e+ (contract(G,dg,G))*e**2
        B=biv(q,dg)+biv(dg,q)
        P=Q0@F+(B@C)*e**2;T=(star@F)*(1/S)
        # vacuum test via the Ricci contraction
        Ric=mat(4,4,lambda i,j:J())
        for u,(i,j) in enumerate(pairs):
            for v,(k,l) in enumerate(pairs):
                for b,d,m,n,t in [(j,l,i,k,1),(i,k,j,l,1),(j,k,i,l,-1),(i,l,j,k,-1)]:
                    Ric[b,d]+=t*(q[m,n]*F[u,v]+dg[m,n]*C[u,v]*e**2)
        require(not Ric.any(), Ric)
        return P,T,constant(A),constant(B),constant(F)
    f2=field(H2,-1,h)
    Y=moments(2*p,1)
    out=[]
    for H,lx in [(H1,h),(reflected,-h.flip())]:
        X=moments(h+lx,2)
        U1,D1,G1,B1,F1=field(H,1,lx);U2,D2,G2,B2,F2=f2
        cap=0
        q0=constant(q)
        A12=contract(G1,q0,G2)+contract(G2,q0,G1)
        P12=constant(Q0)@A12+B1@F2+B2@F1
        D12=(star@A12)*(1/S.const())
        scalar=2*sum(P12.diagonal())
        # Einstein symbol on TT fields, derivative at fixed profiles
        N=S.const()*tr(q0@constant(H)@q0,constant(H2))*(q0[0,3]-w.const()*q0[0,0])
        cap=4
        # The e^2 terms include the mixed curvature and Weyl trace subtraction.
        U12=U1@U2+U2@U1+P12@R*e**2+R@P12*e**2
        A0=tr(R,R)*4;B0=tr(R,Rdual)*4
        def cube(T,V,W,D,H0):
            return saddle(S*(8*(tr(U12,T)+tr(R@U1+U1@R,W)+tr(R@U2+U2@R,V)+tr(R@R,D)*e**2)-scalar*H0*e**2/2),Y,X)
        ev=cube(R,U1,U2,P12,A0);od=cube(Rdual,D1,D2,D12,B0)
        A1=8*tr(R,U1).const();A2=8*tr(R,U2).const()
        J1=4*(tr(Rdual,U1)+tr(R,D1)).const();J2=4*(tr(Rdual,U2)+tr(R,D2)).const()
        require(not ev.get() and not ev.get(k=1) and not od.get() and not od.get(k=1), 'beam.py:208')
        out.append([N,J(ev.get(k=2)),J(od.get(k=2)),2*S.const()*A1*A2,2*S.const()*J1*J2,S.const()*(A1*J2+J1*A2)])
    a0,b0=out
    require(not a0[0] and not b0[1] and not b0[2], 'beam.py:211')
    C3=180*(s*s-1)*(7*s**4-30*s*s+31)/(s**11*(s*s+3)**2)
    C4=4608*(s*s-1)/(s**11*(s*s+3)**4)
    require(not (a0[1]/b0[0]-C3), (a0,b0,C3))
    require(not ((a0[2]/b0[0])**2+C3**2), 'beam.py:215')
    require(not (a0[3]-b0[3]) and not (a0[4]+b0[4]), 'beam.py:216')
    require(not (2*a0[3]/b0[0]-C4) and not (2*b0[4]/b0[0]-C4), 'beam.py:217')
    require(not ((b0[5]**2-a0[5]**2)/b0[0]**2-C4**2/4), 'beam.py:218')
    return dict(s=str(s.get()),a=str(a.get()),channels=[[str(z.get()) for z in row] for row in out],cubic=str(C3.get()),quartic=str(C4.get()))
if __name__=='__main__':
    require(sys.argv[1:]==['61','120'], 'beam range')
    rows=[]
    for i in range(int(sys.argv[1]),int(sys.argv[2])+1):
        t=time.time();row=run(i,60);rows.append(row)
        print(i,round(time.time()-t,2),row['cubic'],flush=True)
        with open('beam.json','w') as f:json.dump(rows,f,indent=2)
