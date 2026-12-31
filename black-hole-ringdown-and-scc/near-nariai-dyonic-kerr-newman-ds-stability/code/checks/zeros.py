"""Independent Acb shooting from B2. Only input from the reference is the proposed centers.
Use a mesh chosen once on an outer box. Keep the two 2x2 equation matrices
independent from the supplied functions. Validate by a frozen approximate inverse."""
import os,json
from flint import arb as A,acb as C,acb_poly as P,ctx
ctx.prec=1024
ctx.threads=1
X=P([0,1])
I=C(0,1)
R=A('1e-19')
r=A('1e-56')
h0=A('1e-73')
N=440
rho=A('.52')
box=lambda b:C(A(0,b.upper()),A(0,b.upper()))
data=json.load(open('independent/enclose.json'))
refs={'II-15':('.389936072','-.084227083'),'II-20':('.398840564','-.086193397'),
      'III-15':('.489254738','-.090072251'),'III-20':('.500748600','-.092517838')}
def geometry(key):
    global a,h,Xi,M,Q,q,e,k,D,ends
    if key in refs:
        l=int(key.split('-')[1])
        a=A(1)/5
        h=A(1)/(l*l)
        M=A(1)
        Q=A(2)/5
        q=Q*Q
    else:
        x=A(key)
        a=x-A('.01')
        c=2*x+A('.59') # .21 -> 1.01, .215 -> 1.02, .22 -> 1.03
        h=1/(1+x+x*x+c*(1+x+c)+a*a)
        q=x*c*(1+x+c)*h-a*a
        M=(x+1)*(x+c)*(c+1)*h/2
        Q=q.sqrt()
    Xi=1+h*a*a
    b=M*M-q*(1-h*a*a)
    k=(b*b+4*h*a*a*q*q).sqrt()
    e=(k-b)/(2*h*q)
    D=-h*X**4+(1-h*a*a)*X**2-2*M*X+a*a+q
    if key in refs:
        def root(start,sign):
            t=A(start)
            for _ in range(12): t=(t-D(t).real/D.derivative()(t).real).mid()
            u=t+A(0,'1e-190')
            assert sign*D(u.lower()).real<0<sign*D(u.upper()).real and sign*D.derivative()(u).real>0
            return u
        ends=(root(2,1),root(l,-1))
    else: ends=(A(1),c)
    assert ends[1]>ends[0]>e.sqrt()>0
    assert all(D(x).contains(0) for x in ends)
def systems(w,l):
    Z=(a*a+e)*w-2*a*Xi
    P0=X**2-e
    U=(M*e-q*X)*(1/Q)
    T=(3*M/(2*Q))*P0+3*U
    f=2*I*Q*(M*X-q)*(Z/k)
    H=(X**2+a*a)*w-2*a*Xi
    A0=P0*(D.derivative()*A(".5")+I*H)+(2*I*q*Z/k-3*X)*D
    mu=lambda x:C(1)/2+I*H(x)/D.derivative()(x)
    eq=(P0*D,A0,T-(U+f+l*P0),D*(f-T-U-l*P0),-A0)
    yield eq,ends,(-mu(ends[0]),mu(ends[1])),A(1) if ends[0]>1 else A(1)/128
    L=X**2+e/(a*a)
    B=(1-X**2)*(1+h*a*a*X**2)
    s=L*(B.derivative()*A(".75")-2*Xi+a*(1-X**2)*w)-B*(3*X+2*q*Z/(k*a))
    g=(3*M/(2*Q))*(X**2-e/(a*a))+2*M*Q*X*(Z/(a*k))
    u=M*e/(a*a*Q)-l*L
    yield (L*B,s,u+g,B*(g-u),L*B.derivative()*A(".5")-s),(A(-1),A(1)),(A(3)/4,A(7)/4),A(1)
def march(problem,side,mesh):
    eq,ends1,ind,scale=problem
    t=ends1[side]
    mid=sum(ends1)/2
    state=None
    for step in range(100):
        germ=int(step==0)
        nu=ind[side] if germ else C(0)
        for power in (range(15) if step==len(mesh) else [mesh[step]]):
            delta=(mid-t)/(2**power)
            y=P([t,delta])
            d=eq[0](y)
            mat=[z(y)*delta for z in eq[1:]]
            # Use scaled components (u,v/scale) on every step
            mat[1]*=scale
            mat[2]*=1/scale
            L=max(d.degree()-germ,1-germ+max(z.degree() for z in mat))
            block=lambda i:tuple(z[i] for z in mat)
            norm=lambda a,b,c,g:max((abs(a)+abs(b)).upper(),(abs(c)+abs(g)).upper())
            diag=abs(d[germ])*(N+1-abs(nu))-germ*norm(*block(0))
            taps=[(j,d[germ+j],*block(germ+j-1)) for j in range(1,L+1)]
            if diag>sum((norm(*m)+abs(v)*(N+1+abs(nu)))*rho**(-j) for j,v,*m in taps):
                break
        else: raise ArithmeticError('stencil does not contract')
        if step==len(mesh): mesh.append(power)
        a,b,c,g=block(0)
        if germ:
            assert d[0].contains(0) and c.contains(0)
            z=nu*d[1]
            assert ((a if side else g)-z).contains(0)
            if not side: assert abs(z-a)>0
            state=(C(1),C(0)) if side else (b/(z-a),C(1))
        vs=[state]
        for n in range(1,N+1):
            p1=p2=C(0)
            for j,v,a1,b1,c1,g1 in taps[:n]:
                u,w=vs[n-j]
                v1=v*(nu+(n-j))
                p1+=(a1-v1)*u+b1*w
                p2+=c1*u+(g1-v1)*w
            if germ:
                x=(nu+n)*d[1]-a
                y=(nu+n)*d[1]-g
                # c vanishes exactly, make use of triangularity.
                assert abs(x)>0 and abs(y)>0
                t2=p2/y
                vs.append(((p1+b*t2)/x,t2))
            else:
                vs.append((p1/(n*d[0]),p2/(n*d[0])))
        # Maximum rather than sum, scaled by the actual lag.
        err=box(max((norm(u,0,v,0)*rho**i).upper() for i,(u,v) in enumerate(reversed(vs[-L:])))*rho/(1-rho))
        state=tuple(sum(col)+err for col in zip(*vs))
        assert all(z.is_finite() for z in state)
        if power==0:
            assert len(mesh)==step+1
            return state
        t+=delta
    raise ArithmeticError('mesh length')
def check(key):
    geometry(key)
    grids=[[[],[]],[[],[]]]
    def evaluate(w,l):
        result=[]
        for system,gr in zip(systems(w,l),grids):
            u,v=march(system,0,gr[0])
            p,t=march(system,1,gr[1])
            result.append(u*t-v*p)
        return result
    W,L=[C(*data[key][k]).mid() for k in ['omega','lam']]
    assert W.imag+r<0
    M0=max(abs(u).upper() for u in evaluate(W+box(R),L+box(R)))
    f,g=evaluate(W,L)
    p,q=evaluate(W+h0,L)
    t,u=evaluate(W,L+h0)
    B=[(p-f)/h0,(t-f)/h0,(q-g)/h0,(u-g)/h0]
    a,b,c,d=B
    det=a*d-b*c
    assert abs(det)>0
    # Fixed exact dyadic preconditioner (no inversion of a function of the unknown).
    x,y,v,w=[(q/det).mid() for q in (d,-b,-c,a)]
    assert abs(x*w-y*v)>0
    discrepancy=sum(map(abs,(1-x*a-y*c,x*b+y*d,v*a+w*c,1-v*b-w*d)))
    base=abs(x*f+y*g)+abs(v*f+w*g)
    size=abs(x)+abs(y)+abs(v)+abs(w)
    # Bound I-CDF throughout radius r by Cauchy coefficients along both axes.
    t=r/R
    lip=discrepancy+size*M0*(2*h0/(R*(R-h0))+((2/(1-t)**3-2)/R))
    print(key,'steps',[list(map(len,g)) for g in grids],'offset/r',base.str(6),'/',r.str(3),'lip',lip.str(5))
    assert base<r/2 and lip<A('.5')
    if key in refs:
        ref=C(*refs[key])
        err=abs(W/Xi-ref)+r
        print('table error',key,err.str(14))
        assert err<A('1.62e-9') and abs(W-ref)>A('1e-5')+r
for key in data: check(key)
print('ZEROS-OK')
