"""Taylor shooting for analytic GMG modes. Independent regular data at all three ends."""
import sys
from flint import arb as B, acb as C, acb_poly as P, acb_series as S, acb_mat as Mat, ctx
from scaled import equations
if not __debug__: raise RuntimeError("requires checks enabled")
ctx.prec=420
def norm(p):
    return sum((v.abs_upper() for v in p.coeffs()),B(0)).upper()
def box(r):return C(B(0,r),B(0,r))
class T:
    # Algebra of polynomial prefixes plus an l1 remainder, supported above N.
    def __init__(self,p,e=0):
        self.p=p if isinstance(p,P) else P([p])
        self.e=B(e)
    def __neg__(a):return T(-a.p,a.e)
    def __add__(a,b):
        if isinstance(b,T):return T(a.p+b.p,a.e+b.e)
        return T(a.p+b,a.e)
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,T):return T(a.p*b,a.e*abs(b))
        p=a.p*b.p
        return T(p.truncate(N+1),norm(p.right_shift(N+1))+a.e*(norm(b.p)+b.e)+norm(a.p)*b.e if valid else 0)
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,T):return a*(C(1)/b)
        q=P((S(a.p.coeffs())/S(b.p.coeffs())).coeffs())
        if not valid:return T(q)
        gap=b.p[0].abs_lower()-norm(b.p.right_shift(1))-b.e
        if not gap>0:raise ValueError(('denominator',b.p[0],gap))
        return T(q,(a.e+norm((q*b.p).right_shift(N+1))+norm(q)*b.e)/gap)
    def __rtruediv__(a,b):return T(b)/a
    def val(a):return a.p(1)+box(a.e)

def coeff(q,t,a,n):
    g=1+q
    m=t*n-2*(1+q*a)/g
    l=1-a+m-q*t*n
    da=(1-a)*((1+q*a)*t*n-((3*q+1)*a+2)/g)
    F=-(n*n*t*(a*q*g*(t-1)+q*q*(1-3*t)+q*(t-1)+4*t-2)
        +n*(a*(3*q+1-(13*q+3)*t)+(2*q-8)*t+2)+2*(3*q+1)*a+4)/g
    return m,l,da,F
def rhs(q,x,h,kind,u,a,n):
    t=x+h*u
    m,l,da,F=coeff(q,t,a,n)
    k=(1 if kind=='c' else h*u/t)/(2*l)
    return k*da,(1/(2*t*l) if kind=='s' else k/(t-1))*F
def background(q,x,h,kind,y):
    # u dy/du, exact singular compatibility by construction
    sing=kind in ('c','s')
    if sing:
        ctx.cap=2
        jac=Mat([[w[1] for w in rhs(q,x,h,kind,S([0]),S([y[0],1-j]),S([y[1],j]))] for j in range(2)]).transpose()
        if valid:
            assert jac.trace().real<1 and all(v.contains(0) for v in rhs(q,x,h,kind,C(0),*y))
    z=[[a] for a in y]
    for i in range(1,N+1):
        ctx.cap=i+1 if sing else i
        if sing:
            r=rhs(q,x,h,kind,S([0,1]),*map(S,z))
            w=(i*Mat([[1,0],[0,1]])-jac).solve(Mat([[v[i]] for v in r])).entries()
        else:
            t=S([x,h])
            _,l,da,F=coeff(q,t,*map(S,z))
            d=h/(2*t*l)
            w=[(d*da)[i-1]/i,(d*F/(t-1))[i-1]/i]
        for j in range(2):z[j].append(w[j])
    ctx.cap=N+1
    if not valid:return [T(P(v)) for v in z]
    e=max(v[-1].abs_upper() for v in z)*2+B(2)**(30-ctx.prec)
    for _ in range(9):
        A=[T(P(v),e) for v in z]
        needs=rhs(q,x,h,kind,T(P([0,1])),*A)
        r=max(p.e.upper() for p in needs)/(N+1)
        if r<e:return A
        e=r.upper()*2
    raise ValueError(('tail',x,h,r/e))
def matrix(q,s,x,h,kind,A,ell):
    a,n=A
    t=T(P([x,h]))
    u=T(P([0,h]))
    m,l,da,F=coeff(q,t,a,n)
    H=(1+q*a)/(1-a)
    density=(1-a)/(1+q)*(2*(1+q*a)/(1+q)-(t-1)*n)
    if kind=='s':
        if valid:assert F.p[0].contains(0)
        p=F.p.right_shift(1)
        p[N]+=box(F.e)
        dn=T(p,F.e)/h
    else:dn=F/(t-1)
    dN=t*(2*l*n+dn)
    f=(T(1) if kind=='c' else u/t)/(2*l)
    b=-1/(2*l*t) if kind=='s' else f/(1-t)
    c=-1/(2*l*t*q) if kind=='l' else f/(1-q*t)
    cols=[]
    for j in range(5):
        e=[int(i==j) for i in range(5)]
        r=equations(ell,q,s,t,a,density,n,m,l,H,da,dN,*e,0,0,0,0,0)
        r[1]+=2*q*t*a*r[4]
        r[3]-=2*(m-a)*r[4]
        cols.append([-v*w-(f*((i+s)*l-s) if k==j else 0) for k,(v,w,i) in enumerate(zip(r,[f,b,f,c,f],[ell,ell,ell+2,ell+2,ell+1]))])
    return list(map(list,zip(*cols)))
def linear(M,Y,kind):
    R=Mat([[v.p[0] for v in row] for row in M])
    eye=Mat([[int(i==j) for j in range(5)] for i in range(5)])
    if kind:
        piv={'c':[0,2,4],'s':[1],'l':[3]}[kind]
        free=[j for j in range(5) if j not in piv]
        Y=Mat([R.tolist()[j] if j in piv else eye.tolist()[j] for j in range(5)]).solve(Mat([[int(i==j) for j in free] for i in range(5)]))
        if valid:assert all(v.contains(0) for v in (R*Y).entries())
    Z=[Mat([[v.p[i] for v in row] for row in M]) for i in range(N+1)]
    D=[Y]
    for i in range(1,N+1):
        r=Z[i]*Y
        for j in range(1,i):r+=Z[i-j]*D[j]
        D.append((eye*i-R).solve(r) if kind else r/i)
    out=sum(D[1:],Y)
    if valid:
        g=max(sum(norm(w.p)+w.e for w in row).upper() for row in M)
        if not g<N+1:raise ValueError(('norm',g,N))
        for j in range(out.ncols()):
            p=[P([d[k,j] for d in D]) for k in range(5)]
            err=max((norm(sum(w.p*z for w,z in zip(row,p)).right_shift(N+1))+sum(w.e*norm(z) for w,z in zip(row,p))).upper() for row in M)/(N+1-g)
            for i in range(5):out[i,j]+=box(err)
    return out
def sonic(q,a):
    b=q-3-a*(5*q+1)
    c=a*(3*q+1)+2
    return (-b+(b*b-4*(1-q*q)*c).sqrt())/(2*(1-q*q))
def solve(v,order=55,prove=False,ell=2,debug=False):
    global valid,N
    valid,N=prove,order
    q,n0,a1,ac,nc,w=map(C,v)
    s=C(0,1)*w
    def path(y,kind,points):
        Y=None
        x=points[0]
        for endpoint in points[1:]:
            h=endpoint-x
            A=background(q,x,h,kind,y)
            if prove:
                # physical inequalities for real parameters inside the box
                for j in range(32):
                    u=B(2*j+1,1)/64
                    a,n=[(v.p(u)+box(v.e)).real for v in A]
                    t=(x+h*u).real
                    Q=q.real
                    m,l,da,F=coeff(Q,t,a,n)
                    assert 1>a and 1+Q*a>0 and l>0 and 1>Q*t*a*a
                    assert 2*(1+Q*a)/(1+Q)-(t-1)*n>0
            y=[a.val() for a in A]
            M=matrix(q,s,x,h,kind,A,ell)
            Y=linear(M,Y,kind)
            if debug:print(kind,float(endpoint.real),*[z.str(5) for z in y],float(max(z.rad() for z in Y.entries())),flush=True)
            if not prove:
                Y=Y.mid()
                y=[z.mid() for z in y]
            x=endpoint
            kind=''
        return y,Y
    def grid(*p):return [C(x)/64 for x in p]
    c,U=path([-2/(1+3*q),n0],'c',grid(0,4,6,9,13,19,26,32))
    y=[a1,sonic(q,a1)]
    d,V=path(y,'s',grid(64,54,49,42,32))
    e,W=path(y,'s',grid(64,74,79,86,94,100))
    f,Z=path([ac,nc],'l',[1/q]+grid(127,126,125,123,120,116,110,100))
    r=Mat([a+b+[0]*4 for a,b in zip(U.tolist(),V.tolist())]+[[0]*2+a+b for a,b in zip(W.tolist(),Z.tolist())])
    return [c[0]-d[0],c[1]-d[1],e[0]-f[0],e[1]-f[1],r.det()]
seed=['.49564448076753','6.39481392','.0876749734','.76648076','1.71066456','2.47043468799']
if __name__=='__main__':
    print([a.str(16) for a in solve(seed,int(sys.argv[1]),len(sys.argv)>2,debug=True)])
