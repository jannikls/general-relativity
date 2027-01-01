"""Validated minimal recurrence and adjoint first variations. Run without -O."""
from verified import checked
import sys,json,flint
from flint import arb as R,acb as C,ctx
ctx.threads=1
I=C(0,1)
OPS=checked('operators.json')
N=14400
def box(r):
    a=R(0,r)
    return C(a,a)
def coeff(w,L):
    z=4*I*w
    return (2-z,1-z,4*z-2,-2*z*z+2*z+3-L,-2*z,z*z-4)
def abc(cs,n):
    a,d,b,e,c,f=cs
    u=n*n
    return (u+n*a+d,-2*u+n*b+e,u+n*c+f)
def seed(L):
    w=C('0.37367','-0.08896') if L==6 else C('0.59944','-0.0927')
    for _ in range(5):
        cs=coeff(w,L)
        v=d=C(0)
        for n in range(4096,-1,-1):
            A,B,G=abc(cs,n)
            T=A*v+B
            dt=A*d-4*I*(n+1)*v+16*I*n+64*w+8*I
            if n:
                v=(-G/T).mid()
                d=((-(-8*I*n-32*w)-v*dt)/T).mid()
        w=(w-T/dt).mid()
    return w

def invariant(w,L):
    assert N==120**2
    # Bound for all n >= N, t=1/sqrt(n), z=1-s*t, h in [0,1/2].
    a,d,b,e,c,f=coeff(w,L)
    s=(-4*I*w).sqrt()
    # use a little padding to cover both endpoints of [0,1/120]
    t=R('0.0042','0.0043')
    z=1-s*t
    A=1+a*t**2+d*t**4
    h=R('0.25','0.25')
    U=R('1/4')
    E=-(b+2*a)*s+a*s*s*t+t*(f+e*z+d*z*z)+A*s*h*z
    # |B+A*z_next| >= 1+t*lo; |A*z| <= 1-t*hi
    lo=s.real-abs(t*(b+a*z+t**2*(e+d*z)+A*s*t*h))
    assert 2*(s.real-R('0.75')) > t*(abs(s)**2-R('0.75')**2)
    hi=R('0.75')-t*abs(a+d*t**2)
    assert abs(E)*t+U**2*abs(A) < U*(lo+hi)
    # Backward ratio Lipschitz bound and forward left-solution decay
    assert lo-U*abs(A)>R('0.2')
    assert abs(a+d*t*t)+abs(c+f*t*t)+t*t*abs((a+d*t*t)*(c+f*t*t)) < 20
    assert abs(4*w)<3 and abs(c+f*t*t)<7
    return s
def minimal(w,L):
    s=invariant(w,L)
    v=1-s/120
    rad=R(1)/480+v.rad()
    v=v.mid()
    cs=coeff(w,L)
    ratios=[None]*(N+1)
    for n in range(N,0,-1):
        ratios[n]=v+box(rad)
        A,B,G=abc(cs,n-1)
        T=B+A*v
        if n==1:break
        q=-G/T
        low=T.abs_lower()-A.abs_upper()*rad
        assert low>0,(n,rad)
        rad=(q.rad()+q.abs_upper()*A.abs_upper()*rad/low).upper()
        v=q.mid()
    F=T+A*box(rad)
    a=products(ratios[1:])
    assert max(z.abs_upper() for z in a)<100
    return F,a
def products(items):
    v=C(1); rad=R(0); out=[v]
    for q in items:
        m=v*q
        rad=(m.rad()+rad*q.abs_upper()).upper()
        v=m.mid()
        out.append(v+box(rad))
    return out
def adj(w,L,a):
    cs=coeff(w,L)
    p=products(abc(cs,n-1)[0]/abc(cs,n)[2] for n in range(1,N+1))
    return [z*t for z,t in zip(a,p)]
def slope(w,u,a,b):
    # b is a left sequence at w; a is a right sequence at u
    h=w+u
    D=C(0)
    for n in range(N):
        z=(-4*I*(n+1))*a[n+1]+(16*I*n+32*h+8*I)*a[n]
        if n:z+=(-8*I*n-16*h)*a[n-1]
        D+=b[n]*z
    assert abs(h)<2
    return D+box(b[-1].abs_upper()*N*N*100*200)
def apply(l,e,j,w,a,b):
    val=C(0); size=R(0)
    v=l*(l+1)-2
    for ix,(m,terms) in enumerate(OPS[f'{l}{e}{j}']):
        if not terms:continue
        p=[C(0)]*(1+max(t[0] for t in terms))
        for i,k,re,im in terms:p[i]+=C(R(re),R(im))*w**k
        size+=sum(t.abs_upper() for t in p)/v**m
        # coefficient-vector of (v+3-3x)^(-m) times a or a'
        z=a[:] if ix else [(n+1)*a[n+1] for n in range(N)]
        for _ in range(m):
            prev=C(0)
            for n in range(N):
                prev=(z[n]+3*prev)/(v+3)
                z[n]=prev
        for n in range(N):
            t=C(0)
            for k,c in enumerate(p):
                if k>n:break
                t+=c*z[n-k]
            val+=b[n]*t
    if not size:return C(0)
    val+=box(b[-1].abs_upper()*N*N*100*2*size)
    if e:val/=w**2+(R(v*(v+2))/12)**2
    return val
def solve(l):
    L=l*(l+1)
    w=seed(L)
    radius=R('1e-49')
    assert w.rad()==0
    F,a0=minimal(w,L)
    b0=adj(w,L,a0)
    u=w+box(radius)
    _,a=minimal(u,L)
    D=slope(w,u,a,b0)
    print('ell',l,'center',w,'residual',F,'divided difference',D,'tail left',abs(b0[-1]),flush=True)
    assert F.abs_upper()<radius*D.abs_lower() and D.rad()<abs(D.mid())
    b=adj(u,L,a)
    d=slope(u,u,a,b)
    print('root',u,'derivative',d,flush=True)
    results={}
    for e in [0,1]:
        for j in [0,1,2]:
            shift=-apply(l,e,j,u,a,b)/d
            print('shift',l,['axial','polar'][e],['c3','c4','ct4'][j],shift,flush=True)
            assert shift.rad()<R('1e-29')
            results[e,j]=shift
    a,b,c=[results[1,j]-results[0,j] for j in range(3)]
    def det(x,y):return x.real*y.imag-x.imag*y.real
    print('splitting columns',a,b,c,'quartic determinant',det(b,c))
    assert 0 not in det(b,c)
    p,q=-det(a,c)/det(b,c),-det(b,a)/det(b,c)
    if l==2:
        assert R('0.00660')<det(b,c)<R('0.00661') and 29<p<30 and 14<q<15
    else:
        assert R('-0.10546')<det(b,c)<R('-0.10545') and -6<p<-5 and -5<q<-4
    # Certify one common decimal rounding cell per component.
    def decimal(z):
        k=10**30
        t=(z*k+R('0.5')).floor().unique_fmpz()
        assert t is not None and abs(z*k-t)<R('0.5')
        return ('-' if t<0 else '')+str(abs(int(t))//k)+'.'+str(abs(int(t))%k).zfill(30)
    for (e,j),z in results.items():
        print('rounded',l,['axial','polar'][e],['c3','c4','ct4'][j],decimal(z.real),decimal(z.imag))
    print('null for unit c3, required c4 and ct4:',-det(a,c)/det(b,c),-det(b,a)/det(b,c))
    return u,results,(a,b,c)
if __name__=='__main__':
    for bits in map(int,sys.argv[1:] or [256,512]):
        ctx.prec=bits
        print('python-flint',flint.__version__,'bits',bits,'N',N,flush=True)
        for l in [2,3]:
            u,res,_=solve(l)
            rows=checked('kerr.json')
            for (e,j),z in res.items():
                key=['cubic_even','quartic_1','quartic_2'][j]+['_minus_','_plus_'][e]+str(l)
                dr,di=rows[key]['rows']['0.'][:2]
                error=abs(z-C(dr,di))
                print('distance from published spin-zero table',key,error)
                assert error<R('0.000001')
            for j in [1,2]:
                for e in [0,1]:
                    z=res[e,j]*(-1 if j==1 else -4)
                    print('CKMS fractional',l,e,j,z.real/u.real,z.imag/u.imag)

