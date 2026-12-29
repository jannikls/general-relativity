"""Numerical cross-check only. Run python3 -B -u raw.py [digits order].
Raw inward flux ODE, independent standalone module. Arithmetic is rounded
to midpoints, NO interval claims. Inputs are decimal transcriptions."""
if not __debug__: raise RuntimeError("no optimization")
from pathlib import Path
import sys
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parent/'.vendor'))
from flint import acb as C, acb_series as T, ctx, arb
ctx.dps=80
I=C(0,1)
N=285
ep=[
"""0.831497117577553323061246392365199903993667785794284632007247713037073354949938120531
0.006069950547224263876321485589603624713683445926079810598002269665926869947985560983
0.692133992719436011564636019349746461461773465764204779933751109717891914627341323994
0.454134488521452029958758030897892701229720256833198274768602706776322438237366681193""",
"""0.781932325520991011775244128968422985050587668142440014870686926498660165536457437025
0.003903473891620074269354693500250856004738583086503380036776972737265944938850922044
0.737852915194930653214449292773980181829772576573866684895184593932650356337310602224
0.514747266557614470353508014888346182594984122590622836586092016756307801288213103414"""]
def clean(a):
    assert a.prec>=ctx.cap
    return T([a[i].mid() for i in range(ctx.cap)])
def fmt(a,d=12):
    return a.mid().str(d,radius=False)
def mul(p,q):
    return [sum(p[i]*q[j-i] for i in range(len(p)) if 0<=j-i<len(q)) for j in range(len(p)+len(q)-1)]
def geom(x,f):
    # reconstruct h from polynomial with prescribed roots, r+=1, rc=2
    P=[1]
    for root in [1,2,x,-3-x]: P=mul(P,[-root,1])
    h=(P[2]+(P[2]**2-4*f*P[0]).sqrt())/(-2*f*P[0])
    aa=-f*h*P[0]
    M=h*P[1]/2
    D=[aa/f,-2*M,1-h*aa,0,-h]
    def kap(r):return (-2*M+2*r*(1-h*aa)-4*h*r**3)/(2*(r*r+aa))
    return h,aa.sqrt(),M,D,-kap(2),-kap(x)
def ode(s,L,x,b,f,m,side):
    h,a,M,D,kc,km=geom(x,f)
    w=-I*kc*s
    aa=a*a
    X=1+h*aa
    # E F'=Z, E Z'=H F, H=-(T+E V), derivatives inward.
    if side==0:
        E=[1,0,h*aa-1,0,-h*aa]
        V=[L,0,-b*h*aa]
        K=[a*w-m*X,0,-a*w]
        sign=1
        o,d=1,-1
        grid=[C(1)]
    else:
        E=D
        V=[-L,0,-b*h]
        K=[aa*w-a*m*X,0,w]
        sign=-1
        o,d=side,3-2*side
        grid=[C(t) for t in (['.12','.18','.27','.405','.5'] if side==1 else ['.5'])]
    def translate(P,t):
        out=[P[-1]]
        for k in P[-2::-1]:
            out=mul(out,[o+d*t,d])
            out[0]+=k
        return [clean(v if isinstance(v,T) else T([v])) for v in out]
    t=C(0)
    for nstep,end in enumerate(grid):
        A=translate(E,t)
        H=[-v for v in mul(A,translate(V,t))]
        for j,k in enumerate(mul(translate(K,t),translate(K,t))):H[j]+=sign*k
        step=end-t
        if nstep==0:
            assert abs(A[0][0])<arb('1e-55')
            p=T([C(abs(m))/2]) if side==0 else -I*translate(K,t)[0]/A[1]
            assert abs(((A[1]*p)**2-H[0])[0])<arb('1e-55')
            Y=[T([1])]
            Z=[clean(A[1]*p)]
            for n in range(1,N+1):
                u=v=0
                for k in range(1,min(3,n)+1):
                    q=A[k+1]*(p+n-k)
                    u-=q*Y[-k]
                    v-=q*Z[-k]
                v+=sum(H[k]*Y[-k] for k in range(1,min(6,n)+1))
                q=A[1]*(p+n)
                y=clean((v+q*u)/(q*q-H[0]))
                Y.append(y)
                Z.append(clean(q*y-u))
            scale=(p*step.log()).exp()
        else:
            Y=[a0]
            Z=[b0]
            for n in range(1,N+1):
                u=Z[-1]
                v=sum(H[k]*Y[-1-k] for k in range(min(7,n)))
                for k in range(1,min(5,n)):
                    q=A[k]*(n-k)
                    u-=q*Y[-k]
                    v-=q*Z[-k]
                Y.append(clean(u/(n*A[0])))
                Z.append(clean(v/(n*A[0])))
            scale=1
        def horner(coeff):
            w=0
            for z in reversed(coeff):w=z+step*w
            return clean(scale*w)
        a0,b0=horner(Y),horner(Z)
        t=end
    return a0,d*b0
def G(*args):return ode(*args,0)[1]
def W(*args):
    y,z=ode(*args,1)
    v,u=ode(*args,2)
    return clean(y*u-v*z)
def along(s,L,x,b,f,ds=1,dx=0,db=0):
    # triangular implicit Taylor solve for L, no input L' or L''
    t=T([0,1])
    A=(T([s])+t*ds,T([L]),T([x])+t*dx,T([b])+t*db,f,0)
    gl=G(T([s]),T([L,1]),T([x]),T([b]),f,0)[1].mid()
    ls=[L]
    for j in range(1,ctx.cap):
        ls.append((-G(A[0],T(ls),*A[2:])[j]/gl).mid())
    A=(A[0],T(ls),*A[2:])
    g=G(*A)
    assert all(abs(g[k])<arb('1e-52') for k in range(ctx.cap))
    return W(*A),ls
def solve(s,L,x,b,f,m=0):
    ctx.cap=2
    for it in range(11):
        args=(T([x]),T([b]),f,m)
        a=(T([s,1]),T([L]),*args)
        u,v=W(*a),G(*a)
        res=max(abs(u[0]),abs(v[0]))
        if res<arb('1e-51'):
            print('  s',fmt(s,36),'L',fmt(L,22),'max residual',fmt(res,4),'Newton',it)
            return s,L
        a=(T([s]),T([L,1]),*args)
        h,k=W(*a)[1],G(*a)[1]
        det=u[1]*k-h*v[1]
        s=(s-(u[0]*k-v[0]*h)/det).mid()
        L=(L-(v[0]*u[1]-u[0]*v[1])/det).mid()
    raise ValueError((s,L,res))
def check(i):
    f=C(1)/(i+1)
    s,L,x,b=[C(v).mid() for v in ep[i].split()]
    h,a,M,D,kc,km=geom(x,f)
    import mpmath as mp
    mp.mp.dps=ctx.dps
    roots=mp.polyroots([mp.mpf(fmt(C(v).real,ctx.dps)) for v in reversed(D)])
    print('f',fmt(f),'quartic',*[mp.nstr(q,45) for q in roots])
    assert roots[0]<0<roots[1]<roots[2]<roots[3] and (h*b).real>0
    print('a/M Q/M Lambda*M^2 mu*M M*omega',*[fmt(q,25) for q in (a/M,a*(1/f-1).sqrt()/M,3*h*M*M,M*(h*b).sqrt(),-I*s*kc*M)])
    ctx.cap=4
    jet,ls=along(s,L,x,b,f)
    print('L coefficients',*[fmt(z,26) for z in ls])
    print('raw flux W(s)',*[fmt(jet[k],20) for k in range(4)])
    print('G',fmt(G(T([s]),T([L]),T([x]),T([b]),f,0)[0]))
    dw=[jet[k]*(I/kc)**k*[1,1,2,6][k] for k in range(4)]
    print('raw W and omega derivatives',*[fmt(z,23) for z in dw])
    assert max(map(abs,dw[:3]))<arb('1e-44') and abs(dw[3])>1
    ctx.cap=3
    jb,lb=along(s,L,x,b,f,0,0,1)
    jx,lx=along(s,L,x,b,f,0,1,0)
    A,B,X=jet[3],jb[1],jx[1]
    slope=(-X/B).mid()
    j1,_=along(s,L,x,b,f,1,1,slope)
    j2,_=along(s,L,x,b,f,-1,1,slope)
    tangent=((j1[2]-j2[2])/(2*A)).mid()
    print('A B X B/A tangent db/dx mixed/A',*[fmt(q,18) for q in (A,B,X,B/A,slope,tangent)])
    if i==0:
        sm,lm=solve(C('.28565698636869647','12.697908317291641'),C('3.8596633244952687','.048536479798190652'),x,b,f,2)
        print('m2 Momega beta',fmt(-I*sm*kc*M,53),fmt(sm.real*kc/km,53))
        assert 0<(sm.real*kc/km).real<arb('0.263739')
    if 'quick' in sys.argv:return
    def roots_at(dx,db,models,tol,kind):
        print(kind,'dx db',fmt(dx),fmt(db))
        out=[]
        for z in models:
            init=L+ls[1]*z+ls[2]*z*z+ls[3]*z**3+lx[1]*dx+lb[1]*db
            sol,_=solve((s+z).mid(),init.mid(),(x+dx).mid(),(b+db).mid(),f)
            err=abs((sol-s-z)/tol)
            print('    scaled departure',fmt(err,7))
            assert err<arb('.08') and all(abs(sol-r)>abs(tol)/3 for r in out)
            out.append(sol)
        if db.imag.is_zero():
            nr=sum(abs(z.imag)<arb('1e-32') for z in out)
            print('  real count',nr)
            assert nr==(3 if kind=='inside' else 1)
            assert all(min(abs(z.conjugate()-r) for r in out)<arb('1e-30') for z in out)
        return out
    unity=C(-1,arb(3).sqrt())/2
    for db in (C('1e-12'),C('-1e-12'),I*C('1e-12'),I*C('1e-21')):
        z=(B/A*abs(db))**(C(1)/3)
        if db.imag.is_zero():z=z*(-1 if db.real>0 else 1)
        else:z=z*I
        roots_at(C(0),db,[z,z*unity,z*unity**2],abs(z),'mass')
    dx=C('-1e-7')
    span=(-tangent*dx).sqrt()
    roots_at(dx,slope*dx,[C(0),span,-span],span,'inside')
    # exterior via offset giving normalized depressed polynomial v^3-v+1
    r=C('-1.324717957244746')
    v=(-r+I*(3*r*r-4).sqrt())/2
    roots_at(dx,slope*dx+A/B*span**3,[span*j for j in (r,v,v.conjugate())],span,'outside')
if __name__=='__main__':
    if len(sys.argv)>2:ctx.dps,N=map(int,sys.argv[1:3])
    print('dps',ctx.dps,'order',N)
    for i in range(2):check(i)
