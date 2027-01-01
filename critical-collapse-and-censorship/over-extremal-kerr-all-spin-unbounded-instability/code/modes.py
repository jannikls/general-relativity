"""Independent separated Teukolsky shooting and analytic inclusion. python-flint."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O and PYTHONOPTIMIZE.")
from flint import acb as C, arb as R, ctx, acb_mat
import sys,math,cmath,time,json,resource,flint
ctx.threads=1
I=C(0,1)
def widen(z,r):
    b=R(0,r.abs_upper())
    return z+C(b,b)
def angular(s,m,w,E,tol):
    l=max(s,abs(m))
    def pole(j):
        a=abs(m-j*s)
        A=E-l*(l+1)+w*w+2*j*s*w
        B=-2*w*w-2*j*s*w
        D=w*w
        u,v,t=C(1),C(0),C(0)
        f,g=u,t
        for n in range(2*tol+200):
            t,v,u=v,u,((n*(n+2*l+1)-A)*u-B*v-D*t)/(2*(n+1)*(n+1+a))
            f,g=f+u,g+(n+1)*u
            if n>max(12,2*l) and n%8==0:
                M=max(abs(z).upper() for z in (t,v,u))
                if M*(n+5)*32<R(2)**(-tol) or n>=2*tol+190:
                    # future coefficient ratio majorant rho=3/4
                    if 1+R(2*l+1)/n+(abs(A)+2*abs(B)+2*abs(D))/(n*n)<R(3)/2:
                        return widen(f,4*M),widen(g,(4*n+24)*M)
        raise ArithmeticError("angular majorant")
    a,b=pole(1);c,d=pole(-1)
    return a*d+b*c

def eq(s,m,a,w,E,j):
    # x=r-1. Recessive gauges on the right (+) and left (-).
    d=a*a-1; S=j*s
    B=2*j*I*w; p=1+2*S
    return d,B,2*B+2*(S+1),2*j*I*((2+d)*w-a*m),p*B,p*B+S*(S+1)+2*a*m*w-(a*w)**2-E

def start(Q,x,inv,N,p):
    # f=t^p y; t=x or -1/x. normalized f(infty)=1
    d,B,A,D,F,G=Q
    if inv:
        assert d==0
        B,A,D,p,H=D,2-A,B,0,-F
    else:
        assert (F-p*B).contains(0)
        H=C(0)
    U=G+p*(p+1)-p*A; V=H-p*D; W=p*(p+1)*d
    A=A-2*p; L=-2*p*d
    t=-1/x if inv else x
    b=B*t; h=1/t; k=h*h
    def terms(n,u,v,z):
        return (n*(n+1)-n*A+U)*u,(V-(n-1)*D)*h*v,(W+(n-2)*((n-1)*d-L))*k*z
    u,v,z=C(1),C(0),C(0); f=u; g=v
    for n in range(N):
        z,v,u=v,u,sum(terms(n,u,v,z))/((n+1)*b)
        f+=u;g-=(n+1)*u
    res=abs(sum(terms(N,u,v,z)))+abs(sum(terms(N+1,0,u,v)))+abs(terms(N+2,0,0,u)[2])
    J=1-abs(d*k)
    mu=-b.real-(abs(A)+abs(D*h)+abs(L*k)+abs(b*d*k))/J
    den=mu*J-(abs(U)+abs(V*h)+abs(W*k))/(N+1)
    assert J>0 and den>0,(J,den)
    err=res/den
    f=widen(f,err/(N+1)); g=widen(g,err)
    return (f,-g/x) if inv else (f*h**p,(g-p*f)*h**(p+1))

def step(Q,x,h,bits):
    d,B,A,D,F,G=Q
    d0=x*x+d
    l=h/d0; k=h*l
    a,b,c=-l*(B*x*x+A*x+D),-2*x*l,-k*(F*x+G)
    e,f,g=-k*(2*B*x+A),-k*h*F,-k*h*B
    # y_(n+2) from y_(n+1), y_n, y_(n-1)
    u,v,t=C(0),C(1),C(0); U,V,T=C(0),C(0),h
    y,z=v,C(0); Y,Z=h,h
    N=12
    while not (abs(b)+abs(a)/N+(abs(k)+abs(e)/N+abs(c)/(N*N))*R(5)/4+
               (abs(g)/N+abs(f)/(N*N))*R(25)/16<R(4)/5):
        N=N*2
        if N>2048: raise ArithmeticError((x,h))
    for n in range(max(N+100,bits*3+100)):
        aa=(a+n*b)/(n+2)
        bb=(c+n*e-n*(n-1)*k)/((n+1)*(n+2))
        cc=(f+(n-1)*g)/((n+1)*(n+2))
        u,v,t=v,t,aa*t+bb*v+cc*u
        U,V,T=V,T,aa*T+bb*V+cc*U
        y+=t; z+=(n+2)*t; Y+=T; Z+=(n+2)*T
        if n>=N and n%6==0:
            M=max(q.abs_upper() for q in (u,v,t,U,V,T))
            if M*(n+10)*8 < R(2)**(-bits):
                r=(5*n+40)*M
                return acb_mat([[widen(y,5*M),widen(Y,5*M)],[widen(z,r)/h,widen(Z,r)/h]])
    raise ArithmeticError(('step',x,h,N,M))

def chain(Q,x,points,v,bits,reset=False):
    ms=[]
    for y in points:
        ms.append(step(Q,x,y-x,bits))
        x=y
    while len(ms)>1:
        ms=[ms[j+1]*ms[j] if j+1<len(ms) else ms[j] for j in range(0,len(ms),2)]
    if not ms:return v
    if reset:
        P=ms[0]
        M=abs(P[0,0])-v[1]*abs(P[0,1])
        assert M>0,(P,M)
        # normalized projective image by exact determinant
        return C(1),widen(P[1,0]/P[0,0],v[1]*abs(P.det())/(M*abs(P[0,0])))
    t=ms[0]*acb_mat([[v[0]],[v[1]]])
    return t[0,0],t[1,0]
def route(Q,x,y,frac=.23):
    # endpoints are exact complex dyadics, including joins
    out=[]
    d=float(Q[0]); z=complex(x); end=complex(y)
    while True:
        stepmax=frac*abs(z*z+d)/(abs(z)+math.sqrt(abs(z)**2+abs(z*z+d)))*2
        stepmax=min(stepmax,1.35*abs(z*z+d)/(abs(complex(Q[1])*z*z+complex(Q[2])*z+complex(Q[3]))+(1e-14 if d<1.e-7 else .01)))
        if abs(end-z)<=stepmax:
            out.append(y)
            return out
        z+=(end-z)*stepmax/abs(end-z)
        out.append(C(z.real,z.imag))
        assert len(out)<8000

def radial(s,m,a,w,E,bits,shifted=False):
    d=a*a-1
    small=abs(w)<R(".05")
    throat=(0<d<R(".01") and 0<w.imag<R(".1"))
    xm=C(0) if small or throat else C(-1.35)
    if throat and ctx.prec==512:xm=C(-d.sqrt().mid()/3).mid()
    if shifted:
        xm=C(d.sqrt().mid()/6).mid() if small or throat else C(-1.125)
    def path(Q,x,y):return route(Q,x,y,.21 if shifted else .23)
    def side(j):
        Q=eq(s,m,a,w,E,j)
        inv=j==1 and d==0
        lead=complex(Q[3] if inv else Q[1])
        n=int(.81*bits+28) if shifted else int(.78*bits+24)
        t=-1.24*n/lead
        x=-1/t if inv else t
        x=C(x.real,x.imag)
        v=start(Q,x,inv,n,1+2*j*s)
        if j==1 and 0<d<R('0.0001') and abs(w.imag)>R('.3'):
            # exclude a pole of the logarithmic derivative on the narrow throat
            H=R(1)/(72 if shifted else 64)
            v=chain(Q,x,path(Q,x,C(H)),v,bits)
            _,B,A,D,F,G=Q; h=R(0,H)
            for L in (16,32,64,128):
                if (abs(v[1])<L*abs(v[0]) and
                    (B*h*h+A*h+D).real*L+abs(G+F*h)+(d+H*H)*L*L<0):break
            else: raise ArithmeticError(('cone',v))
            # independently reset normalisation at -H
            x=C(-H)
            return chain(Q,x,path(Q,x,xm),(C(1),R(L)),bits,True)
        if small or throat:
            assert d>0
            y=C((3.25 if shifted else 3)*j)
            return chain(Q,x,path(Q,x,y)+path(Q,y,xm),v,bits)
        if inv:
            # approach match from small negative x
            return chain(Q,x,path(Q,x,xm),v,bits)
        pts=path(Q,x,xm) if j<0 else path(Q,x,C(0))+path(Q,C(0),xm)
        return chain(Q,x,pts,v,bits)
    u,du=side(-1);v,dv=side(1)
    return (xm*xm+d)*(u*dv-v*du)+(2*I*(w*(xm*xm+2*xm+d+2)-a*m)+2*s*xm)*u*v

def both(s,m,a,w,E,bits):
    return [angular(s,m,a*w,E,bits),radial(s,m,a,w,E,bits)]
def run_test():
    for s,m,a,w,E in [(2,1,R(1),C(.783,.791),C(5.02,-1.82)),(2,1,R('1.000001'),C(.783,.791),C(5.02,-1.82)),(2,1,R('1.1'),C(.745,.722),C(4.94,-1.86)),(2,0,R('1.4'),C(0,7.07),C(17.37))]:
        for bits,rr in [(120,0),(50,1e-6),(180,0)]:
            now=time.time()
            print(a,bits,rr,both(s,m,a,widen(w,R(rr)),widen(E,R(rr)),bits),time.time()-now,flush=True)
if __name__=='__main__' and sys.argv[1]=='test':
    ctx.prec=256
    run_test()

def include(s,m,a,w,E,label,goal=None):
    """Check a ball in the complex max-norm by Cauchy and contraction."""
    print('start',label,flush=True)
    b=ctx.prec
    if not goal: goal=100 if b==256 else 205
    wb=goal+(95 if "throat" in label else 60)
    def val(w,E,n):
        return acb_mat([[v] for v in both(s,m,a,w,E,n)])
    def col(w,E,n,h):
        f=val(w,E,n)
        g=(val(w+h,E,n)-f)/h
        j=(val(w,E+h,n)-f)/h
        return f,acb_mat([[g[i,0],j[i,0]] for i in range(2)])
    for n in ([110,130,wb,wb,wb,wb,wb] if "birth" in label else [78,84,108,140,wb,wb,wb,wb,wb]):
        h=R(2)**(-int(n*.44))
        f,D=col(w,E,n,h)
        c=D.mid().solve(f.mid())
        w=(w-c[0,0]).mid();E=(E-c[1,0]).mid()
        size=max(abs(c[i,0]).upper() for i in range(2))
        print('iteration',n,complex(w),complex(E),float(size),flush=True)
        if n==wb and size<R(2)**(-goal-6):break
    ext=44 if 'birth' in label or 'throat' in label else 32
    if "throat" in label:ext=55
    R0=R(2)**(-ext)
    r=R(2)**(-goal)
    h=R(2)**(-goal+4)
    if m==0:w=C(0,w.imag);E=C(E.real)
    f,D=col(w,E,wb,h)
    B=D.mid().inv().mid()
    assert not B.det().contains(0)
    big=val(widen(w,R0),widen(E,R0),90 if "birth" in label else 66)
    T=B*big
    a0=B*f
    rem=B*D-acb_mat([[1,0],[0,1]])
    stats=[]
    for i in range(2):
        M=abs(T[i,0])
        base=abs(a0[i,0])/r
        first=sum(abs(rem[i,j]) for j in range(2))
        diff=2*M*h/R0**2/(1-h/R0)
        higher=M*2/R0*((1-r/R0)**(-3)-1)
        K=base+first+diff+higher
        print('K',*[float(t.upper()) for t in (base,first,diff,higher,K)],flush=True)
        assert K<1
        stats.append([t.upper().str(12) for t in (M,base,first,diff,higher,K)])
    assert r<h<R0
    assert w.imag>r or 'birth' in label
    return dict(case=label,spin=s,m=m,a=str(a),omega=str(widen(w,r)),E=str(widen(E,r)),center=[str(w),str(E)],radius_exp2=-goal,
                outer_exp2=-ext,step_exp2=-goal+4,order_target=wb,rows=stats)
def emit(name,data):
    with open(name+'.json','w') as f:
        json.dump(dict(host='run-A' if name=='cross' or ctx.prec==256 else 'run-B',bits=ctx.prec,flint=flint.__version__,
            maxrss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,results=data),f,indent=2)
if __name__=='__main__' and sys.argv[1]!='test':
    ctx.prec=int(sys.argv[1])
    out=[]
    for t in sys.argv[2:]:
        if t[:1]=='k':
            a=R(t[1:]);m=0;w=C(0,7.07 if a>R("1.2") else 6.75);E=C(17.37 if a>R("1.2") else 14)
        else:
            a=(1+R(t[1:])**2).sqrt() if t[:1]=='e' else R(t)
            m=1;w=C(.78,.79) if a<R('1.05') else C(.75,.72);E=C(5,-1.8)
        out.append(include(2,m,a,w,E,t))
        emit('mode'+sys.argv[1],out)
