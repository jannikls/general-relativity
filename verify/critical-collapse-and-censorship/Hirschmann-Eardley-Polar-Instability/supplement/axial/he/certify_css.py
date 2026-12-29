"""Taylor shooting for analytic CSS solutions. Variables are Cartesian even for complex growth rates."""
from common import *
from math import sqrt,pi
import time, pickle
I=acb(0,1)
def rot(v):return [-v[1],v[0]]
def dot(v,u):return sum(x*y for x,y in zip(v,u))
def invrot(a,w,v):
    return [(a*x-w*y)/(a*a+w*w) for x,y in zip(v,rot(v))]
def endpoints(p):
    w,b,v,A,r,s=p[:6]
    u=[r,s]
    V=invrot(A-1,w,u)
    left=[1,b,v,0,v,0]
    right=[A,A-1,*V,*u]
    if len(p)>6:
        L,dB,dy,dA,du,dj=p[6:]
        dU=[du,dj]
        dV=invrot(A-1-L,w,[x-dA*y for x,y in zip(dU,V)])
        left += [0,dB,1,dy,1,dy]
        right += [dA,dA,*dV,*dU]
    return [[acb(x) for x in l] for l in (left,right)]
# Graph used for both Taylor recursion and independent polynomial substitution
class Expr:
    def __init__(self,id):self.id=id
    def __add__(self,y):return node('+',self,y)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):return node('*',self,y)
    __rmul__=__mul__
def leaf(x):
    if isinstance(x,Expr):return x
    G.append(('c',acb(x),0))
    return Expr(len(G)-1)
def node(op,x,y):
    i,j=leaf(x).id,leaf(y).id
    G.append((op,i,j))
    return Expr(len(G)-1)
def system(y,t,x0,h,w,L):
    # outputs M t y' = N and delta-M t y_bg' contribution
    x=t*h+x0
    A,c,*_=y
    b=1+t*h*c if x0==1 else c
    dA,dc=y[6:8] if L is not None else (0,0)
    db=t*h*dc if x0==1 else dc
    g=1 if x0==0 else t*h
    d=1 if x0==0 else x
    E=1-A+x*x*dot(y[2:6],y[2:6])*acb('0.5')
    M=[d,d]
    N=[g*A*E,(b*(A-1)-x*c if x0==1 else g*b*(A-1))]
    H=[0,0]
    S=[g*(dA*E+A*(-dA+x*x*dot(y[2:6],y[8:12]))),
       db*(A-1)+b*dA-x*dc if x0==1 else g*(db*(A-1)+b*dA)]
    for e,j,k in [(1,2,4),(-1,4,2)]:
        v,u=y[j:j+2],y[k:k+2]
        dv,du=(y[j+6:j+8],y[k+6:k+8]) if L is not None else ([0,0],[0,0])
        if x0==1 and e==1:
            m,dm,l=x*(1-c),-x*dc,1
        else:m,dm,l=d*(x-e*b),-e*d*db,g
        for a in range(2):
            M.append(m)
            H.append(dm)
            N.append(l*(x*(rot(v)[a]*w-v[a])+e*b*(A*v[a]-u[a])))
            if L is not None:
                S.append(l*(x*(rot(dv)[a]*w-dv[a]*(1+L))+e*(db*(A*v[a]-u[a])+b*(dA*v[a]+A*dv[a]-du[a]))))
    if L is not None:return M+M,N+S,[0]*6+H
    return M,N,[0]*6
def graph(y,x,h,p):
    global G
    G=[]
    m=len(y)
    Y=[leaf(q) for q in y]
    t=leaf(0)
    M,N,H=system(Y,t,x,h,p[0],p[6] if m>6 else None)
    a,b,c=[[leaf(v).id for v in group] for group in (M,N,H)]
    return G,a,b,c
def coeffs(y,x,h,p,n):
    graph0,a,b,c=graph(y,x,h,p)
    m=len(y)
    z=acb(0)
    vals=[]; grad=[]
    for k,(op,i,j) in enumerate(graph0):
        if op=='c':
            vals.append([i])
            grad.append([acb(int(r==k)) for r in range(m)])
        elif op=='+':
            vals.append([vals[i][0]+vals[j][0]])
            grad.append([u+v for u,v in zip(grad[i],grad[j])])
        else:
            vals.append([vals[i][0]*vals[j][0]])
            grad.append([u*vals[j][0]+v*vals[i][0] for u,v in zip(grad[i],grad[j])])
    C=acb_mat([grad[k] for k in b])
    B=acb_mat(m,m)
    for i in range(m):
        B[i,i]=vals[a[i]][0]
        if i>=6:B[i,i-6]=vals[c[i]][0]
    D=[[] for i in y]
    ops=[(op,vals[k],vals[i],vals[j]) if op!='c' else ('c',vals[k],None,None) for k,(op,i,j) in enumerate(graph0) if k>=m+1]
    fixed=set(id(v) for op,v,_,_ in ops if op=='c')
    work=[]
    for op,v,r,s in ops:
        if op=='*':
            if id(r) in fixed:op='r'
            elif id(s) in fixed:op='s'
            elif r is vals[m]:op='t'
            elif s is vals[m]:op='u'
            if op in ('r','s') and id(r) in fixed and id(s) in fixed:fixed.add(id(v))
        work.append((op,v,r,s))
    # The current unknown is set to zero in the residual, then backfilled.
    for l in range(1,n+1):
        for v in vals[:m]:v.append(z)
        vals[m].append(acb(int(l==1)))
        for op,v,r,s in work:
            if op=='c':v.append(z)
            elif op=='r':v.append(r[0]*s[l])
            elif op=='s':v.append(s[0]*r[l])
            elif op=='t':v.append(s[l-1])
            elif op=='u':v.append(r[l-1])
            elif op=='+':v.append(r[l]+s[l])
            else:v.append(sum(u*w for u,w in zip(r,reversed(s))))
        rhs=[vals[b[i]][l]-dot(vals[a[i]][1:l],reversed(D[i]))-(dot(vals[c[i]][1:l],reversed(D[i-6])) if i>=6 else 0) for i in range(m)]
        sol=(l*B-C).solve(acb_mat([[v] for v in rhs])).entries()
        for i,v in enumerate(sol):
            D[i].append(l*v)
            vals[i][l]=v
        # exact coefficient update by chain rule through each node
        delta=sol+[z]
        for op,v,r,s in ops:
            if op=='c':delta.append(z)
            else:
                _,i,j=graph0[len(delta)]
                dv=delta[i]+delta[j] if op=='+' else r[0]*delta[j]+s[0]*delta[i]
                delta.append(dv)
                v[l]+=dv
    return [acb_poly(v) for v in vals[:m]]
def seed():
    b=1/5.003538
    w=1.9154446
    A=1.39707205
    V=-2*sqrt(4*pi)*complex(.020305344,.007153158)/b/(A+1j*w)
    U=V*(A-1+1j*w)
    return list(map(acb,[w,b,-.67217263*sqrt(4*pi)/b,A,U.real,U.imag]))
grid=[[0,32,55,90,145,220,320,450,600,750,900,1024],[4096,3260,2580,2040,1620,1290,1024]]
def shoot(p,n,verify=False,record=None):
    out=[]
    for y,knots in zip(endpoints(p),grid):
        for j,k in zip(knots,knots[1:]):
            x=acb(j)/4096; h=acb(k-j)/4096
            P=coeffs(y,x,h,p,n)
            y=[q(1) for q in P]
            if verify: validate(P,x,h,p,y,n,record)
            else:y=[v.mid() for v in y]
            if j==4096:
                y[1]=1+h*y[1]
                if len(p)>6:y[7]*=h
        out.append(y)
    return [a-b for a,b in zip(*out)]
def col(y):return acb_mat([[v] for v in y])
def matrix(cols):return acb_mat(cols).transpose()
def add(p,d):return [(x+y).mid() for x,y in zip(p,d)]
def diff(fun,p,h):
    f=fun(p)
    return matrix([[(u-v)/h for u,v in zip(fun(add(p,[h*int(i==j) for i in range(len(p))])),f)] for j in range(len(p))])
def solve(p,base=[]):
    def fun(p):return shoot(base+p,n)[len(base):]
    ctx.dps=55
    n=34
    if base:
        f=fun(p)
        M=matrix([[u-v for u,v in zip(fun(add(p,[int(i==j) for i in range(6)])),f)] for j in range(1,6)])
        p=add(p,[0]+acb_mat(M.tolist()[:5]).solve(-col(f[:5])).entries())
    J=diff(fun,p,acb("1e-22")).mid()
    for n in (34,48,65,84,108,116):
        ctx.dps=max(55,int(n*.55)+15)
        start=time.time()
        f=col(fun(p))
        d=J.solve(-f).mid()
        print(n,round(time.time()-start,2),max(float(abs(x)) for x in d.entries()),(p[0]+d[0,0]).str(94),flush=True)
        p=add(p,d.entries())
    return p
def save(p,name):
    with open(name+'.txt','w') as f:
        for x in p:print(x.real.str(110,radius=False),x.imag.str(110,radius=False),file=f)
def read(name):
    ctx.dps=135
    return [acb(*l.split()).mid() for l in open(name+'.txt')]
def refine(name,base=[]):
    p=read(name)
    ctx.dps=72
    J=diff(lambda x:shoot(base+x,60)[len(base):],p,acb("1e-36")).mid()
    ctx.dps=143
    for n in ([165,202,215] if base else [178,214,220,225]):
        f=col(shoot(base+p,n)[len(base):])
        d=J.solve(-f).mid()
        p=add(p,d.entries())
        print(name,n,max(float(abs(x)) for x in d.entries()),p[0],flush=True)
    save(p,name+'_root')
def norm(q,k=0):
    return sum((c.abs_upper() for c in q.coeffs()[k:]),arb(0)).upper()
def box(r):return acb(arb(0,r),arb(0,r))
def validate(P,x,h,p,y,n,record):
    # Bound errors in the Euler derivatives. Modes are triangular over the background.
    m=len(P)
    D=[q.derivative().left_shift(1) for q in P]
    G,a,b,c=graph([v[0] for v in P],x,h,p)
    scale=arb(10000)
    vals=[]; lip=[]
    for k,(op,i,j) in enumerate(G):
        if k<m:q=P[k];l=arb(1) if k<6 else scale
        elif k==m:q=acb_poly([0,1]);l=arb(0)
        elif op=='c':q=acb_poly([i]);l=arb(0)
        elif op=='+':q=vals[i]+vals[j];l=lip[i]+lip[j]
        else:
            q=vals[i]*vals[j]
            l=(norms[i]+lip[i]*arb('1e-10'))*lip[j]+(norms[j]+lip[j]*arb('1e-10'))*lip[i]
        if k==0:norms=[]
        vals.append(q);lip.append(l.upper());norms.append(norm(q))
    for block in range(m//6):
        bounds=[]
        for i in range(6*block,6*block+6):
            M,N,H=[vals[ids[i]] for ids in (a,b,c)]
            R=M*D[i]-N
            if block:R+=H*D[i-6]
            assert all(R[j].contains(0) for j in range(n+1)),(x,i)
            # reciprocal in the Wiener algebra
            ctx.cap=24
            U=acb_poly(acb_series(M.coeffs()[:24]).inv().coeffs())
            beta=(1-norm(1-U*M))/norm(U)
            L=lip[b[i]]+lip[a[i]]*(norm(D[i])+arb('1e-10'))
            defect=norm(R,n+1)
            if block:
                L+=lip[c[i]]*(norm(D[i-6])+arb('1e-10'))
                defect+=norm(H)*tail[0]
                # Background norm may exceed the mode norm. Use a common ball.
            margin=beta-L/(n+1)/(scale if block else 1)
            assert margin>0,(x,i,float(beta),float(L))
            bounds.append((defect/margin).upper())
        rad=max(bounds)*2+arb('1e-150')
        if not block:tail=[rad]
        else:tail.append((rad+scale*tail[0]).upper())
        assert tail[-1]<arb('1e-10')
        for i in range(block*6,block*6+6):y[i]+=box(tail[-1]/(n+1))
    if record is not None:record.append((x,h,P,tail))

if __name__=='__main__':
    import sys
    from certify_run import certify
    for target in sys.argv[1:] or ['background','real','pair','decay1','decay2','decay3']:
        certify(target)
