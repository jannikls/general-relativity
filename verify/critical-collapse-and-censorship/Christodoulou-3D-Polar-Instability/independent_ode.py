"""Independent integration in logit time. No saved data are read.
python3 -B independent_ode.py [denominator ell lo|hi|both]
"""
import sys
from pathlib import Path
if not __debug__: raise SystemExit("need checks")
from flint import arb as R, arb_series as S, arb_mat as Mat, ctx, __FLINT_VERSION__
ctx.prec=256
NC=256
ctx.cap=NC+3
cases={(16,2):(3963778590438653134,1,20),(16384,2):(4068831,10,11),
       (16384,3):(2034305,10,11),(16384,4):(1220527,10,11)}
def box(a):return R(0,abs(a).abs_upper())
def rhs(z,X,chart='log'):
    # F = d D X. D = z B partial_z. logit derivative = F/B.
    h=X[0]; d=1-z
    a=k+h; g=g0-d*a*a; B=2-g
    H=z*k+(z-g)*h
    E=z*(1+s)-g
    scale=1/B
    if chart=='origin':scale=scale/d
    if chart=='tail':scale=scale/z
    out=[H*scale]
    for i in range(1,len(X),8):
        c,t,f,p,w,j,v,m=X[i:i+8]
        P=g*(D2*c+(L//2+1)*m)-(j+4*w)*(L//2)
        dv=P-g*v
        df=d*p-H*v/C
        dm=2*h*df
        dj=g*(dm+d*((L//2-1)*t+4*h*f-2*m))-d*(1+g-h*h)*j
        dt=E*t+z*s*c+2*(j+2*w-g*m)
        H1=z*B*a-g*(1+h*h-g)*h
        dp=E*p+(z*s+L*g)*f-h*(P+L*w)+(v*H1+H*(dv+v*(z*a*a-C)))/C
        out.extend(x*scale for x in (d*t,dt,df,dp,d*(B*w+j),dj,d*dv,dm))
    return out

def majorant():
    # Real triangle bounds on complex polydisc. Use |G-1| <= e.
    r=R(1)/32; z=R(1)/128; d=1+z
    h=c=m=f=r; w=t=p=ell*r; v=j=ell*w
    a=k+h; e=2*k*h+h*h+z*a*a; g=1+e
    H=z*a+g*h; E=z*(1+s)+g
    P=g*(D2*c+(L//2+1)*m)+(j+4*w)*(L//2)
    dv=P+g*v
    df=d*p+H*v/C; dm=2*h*df
    dj=g*(dm+d*((L//2-1)*t+4*h*f+2*m))+d*(1+g+h*h)*j
    dt=E*t+z*s*c+2*(j+2*w+g*m)
    dp=E*p+(z*s+L*g)*f+h*(P+L*w)+(v*(z*g*a+g*(h*h+e)*h)+H*(dv+v*(z*a*a+C)))/C
    assert e<1
    M=max(x.abs_upper() for x in [H,d*t,dt/ell,df,dp/ell,d*(g*w+j)/ell,dj/(ell**2),d*dv/ell**2,dm])/((1-z)*(1-e))
    print("majorant",M.str(6),flush=True)
    assert M<5 # hence derivative on radius 1/128 < 640/3
def center():
    majorant()
    # Linearization obtained by hand. Both columns have identical 8x8 block.
    mat=Mat([[0,1,0,0,0,0,0,0],[0,-1,0,0,4,2,0,-2],
             [0,0,0,1,0,0,0,0],[0,0,L,-1,0,0,0,0],
             [0,0,0,0,1,1,0,0],[0,L//2-1,0,0,0,-2,0,-2],
             [D2,0,0,0,-2*L,-L//2,-1,L//2+1],[0]*8])
    Y=[S([],prec=NC+1) for i in range(17)]
    z=S([0,1],prec=NC+1)
    for n in range(1,NC+1):
        ctx.cap=n+1
        src=[x[n] for x in rhs(z,Y,'origin')]
        Y[0][n]=src[0]/(n+1)
        if n==ell:
            assert all(x.is_zero() for x in src[1:])
            coeff=Mat([[0,1],[0,n],[1,0],[n,0],[0,R(n)/2],[0,n*(n-1)//2],[0,-L//2],[0,0]])
            assert (mat*coeff-n*coeff)==Mat(8,2)
        else:
            coeff=(Mat([[n*int(i==j) for j in range(8)] for i in range(8)])-mat).solve(Mat(list(zip(src[1:9],src[9:]))))
        for i in range(16):Y[i+1][n]=coeff[i%8,i//8]
    x=R(1)/512
    init=[]
    for y in Y:
        b=R(0); a=R(0)
        for t in reversed(y.coeffs()):
            b=b/128+t.abs_upper(); a=a*x+t
        assert b<R(1)/256
        init.append(a+box(R(2)**-490))
    return x,init

def curvature(z,X):
    h=X[0]; d=1-z; g=g0-d*(k+h)**2
    K=g+d*h*h+z*s; out=[]
    for i in [1,9]:
        c,t,f,p,w,j,v,m=X[i:i+8]
        t1=((z+z*s-g)*t+z*s*c+2*j+4*w-2*g*m)/d
        out.append(((t1+(1-h*h)*t)/z**2,
           ((1-K)*d*t-2*d*(j+g*m)-4*g*v+(K-2)*(4*w+z*s*c))/(2*g*z)**2))
    return out

def jet(z,X,n,step,rem):
    # z(T+u) = z / [z+(1-z)exp(-u)] in T=log(z/(1-z)).
    ctx.cap=n+1
    den=(1-z)*S([0,-1],prec=n+1).exp()
    den[0]=1
    Z=z/den
    Y=[S([x],prec=n+1) for x in X]
    for j in range(n):
        ctx.cap=j+1
        for a,b in zip(Y,rhs(Z,Y)):a[j+1]=b[j]/(j+1)
    if rem:return [a[n]*step**n for a in Y]
    out=[]
    for a in Y:
        y=R(0)
        for i in reversed(range(n)):y=y*step+a[i]
        out.append(y)
    return out
def move(z,X,step,n,time):
    for attempt in range(16):
        end=1/(1+511*(-time-step).exp())
        seg=z.union(end); span=R(1,1)*step/2
        tube=X[:]
        for it in range(18):
            test=[x+span*a for x,a in zip(X,rhs(seg,tube))]
            if not all(x.is_finite() and x.abs_upper()<10**40 for x in test):break
            if all(a.contains(b) for a,b in zip(tube,test)):
                err=jet(seg,tube,n,step,True)
                base=jet(z,X,n,step,False)
                return end,time+step,[a+b for a,b in zip(base,err)]
            tube=[a if a.contains(b) else a.union(b)+box(b.rad()/2) for a,b in zip(tube,test)]
        step/=2
    raise ArithmeticError(z)
def freeze(X):
    h,c,t,f,p,w,j,v,m=X
    return c,w,v,f+v*h/C,m+v*h*h/C,j-g0*m
def rows(X):
    # Diagonalize translation at h=1/k, no recursion on unshifted h.
    c,w,v,F,M,J=freeze(X)
    T=g0*(D2*c+M)-L*(J/2+w)
    a=X[0]-1/k
    n0=(L*g0+s)*F-(T+((L-1)*g0+s)*v/C)/k
    n1=(-(1-s)*T+L*q*w)/C+g0*(1-(L+s)*C)*v/(C*C)
    n2=2*k*g0*(q+s)*v/(C*C)
    n3=q*(2*q+s)*v/(C*C)
    A=s-q
    return (n0+A*(X[4]+a*(n1/s+a*(n2/(s+q)+a*n3/(s+2*q)))), A*X[2]+s*c+2*J+4*w)
def tail(z,X):
    ctx.cap=2
    e=1-z
    assert 0<e<R(2)**-116 and 0<X[0]<2/k
    c,w,v,F,M,J=[x+box(R(1)) for x in freeze(X)]
    h=R(1,1)/k
    m=M-v*h*h/C
    tube=[h,c,R(0),F-v*h/C,R(0),w,J+g0*m,v,m]
    force=rhs(R(1),tube,'tail')
    for i in [2,4]:
        tube[i]=box(2*(2+force[i].abs_upper())*beta/(q-s))
        assert tube[i].contains(X[i])
    # Mean value bound with exact dual jets for partial_z, then directional costs.
    diff=[a[1] for a in rhs(S([1+box(e),1],prec=2),tube,'tail')]
    assert e*abs(diff[0])<k/2 and all(e*abs(diff[i])<1 for i in (2,4))
    Y=[S([x,t],prec=2) for x,t in zip(tube,diff)]
    assert all(abs(a[1])*e<R(1)/2 for a in freeze(Y))
    err=[box(e*a[1]/(1+(s-q)/beta)) for a in rows(Y)]
    print("tail radii",*[x.rad().str(5) for x in err])
    return [a+b for a,b in zip(rows(X),err)]
def run(n,l,kind):
    global k,q,ell,L,D2,C,s,g0,beta
    ctx.prec=256;ctx.cap=NC+3
    q=R(1)/n;k=q.sqrt(); g0=1+q; beta=1-q
    ell=l; L=l*(l+1); D2=L*(L-2)//4
    a,b,d=cases[n,l]
    s=R(a, b)/10**d if kind=='both' else R(a+(-b if kind=='lo' else b))/10**d
    C=beta-s
    print(n,l,kind,'bits',ctx.prec,'FLINT',__FLINT_VERSION__,s.str(24),flush=True)
    assert 0<s<q and C>0
    z,X=center()
    first=curvature(z,X)
    count=0; time=R(0)
    while 1-z>R(2)**(-121 if n==16 else -148):
        step=R(1)/(8 if n==16 else 6)
        if time>15:step=R(1)/2
        if time>24:step=R(1)
        z,time,X=move(z,X,step,48 if n==16 else 36,time)
        count+=1
        if count%50==0:print("step",count,(1-z).str(5),max(a.rad() for a in X).str(4),flush=True)
        if kind=='both' and z>R(1)/4:
            second=curvature(z,X)
            for i in range(2):
                a,b=first[0][i],first[1][i]
                c,d=second[0][i],second[1][i]
                bound=abs(a*d-b*c)/max((abs(x)+abs(y)).abs_upper() for x,y in [(a,c),(b,d)])
                assert bound>0
                print('Psi',4*i,'two-point lower',bound.abs_lower().str(12),'z2',z.str(9))
            return
    print("stop",count,(1-z).str(8))
    a,b=tail(z,X[:9]);c,d=tail(z,[X[0],*X[9:]])
    det=a*d-b*c
    print("det",det.str(24))
    assert det<0 if kind=='lo' else det>0
if __name__=='__main__':
    if len(sys.argv)>1:run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
    else:
        for n,l in cases:
            for label in ('both','lo','hi'):run(n,l,label)
