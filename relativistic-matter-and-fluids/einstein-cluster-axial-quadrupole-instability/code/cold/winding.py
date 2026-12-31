"""Interval shooting using scaled local coordinates. Independent implementation.
The exterior propagates v, dv/dr, i.e. the exponential removed everywhere.
"""
from flint import arb as A, acb as C, acb_series as S, ctx
ctx.prec=640
K=A(1331)/1536
M=16*K/25
z=C('0.000009944254122562306340324993580753879658','0.003413962220508347532341074243111876279444')
R=A('1e-6')
def fuzz(b): return C(A(0,b),A(0,b))
def up(x): return abs(x).upper()
def fmt(x):return x.str(9)
def far(l,x):
    # direct inverse-radius coefficients already weighted at x
    a,b=C(0),C(1)
    v,dv=b,a
    n=175
    for j in range(n):
        a,b=b,((6-j*(j+1))*b+(2*M/x)*(j*j-4)*a)/(2*l*x*(j+1))
        v+=b
        dv-=(j+1)*b/x
    d=(abs((n*(n+1)-6)*b-2*M*(n*n-4)*a/x)/(n+1)+abs(2*M*(n*(n+2)-3)*b/x)/(n+2))/x
    L=A('0.0034')
    assert abs(l)>L and l.real>0
    err=d*(6/(L*x)).exp()
    assert err<A('1e-76')
    return v+fuzz(err/L),dv+fuzz(err/(1-2*M/x))

def vacuum(l):
    x=A(30000)
    v,b=far(l,x)
    n=116
    count=0
    while x>5:
        step=-min(x/20,A(300),x-5)
        # z=(r-x)/step. D v'' + E v' + F v=0 (derivatives in z)
        t=S([x,step])
        D,E,F=t*t*(t-2*M),2*step*t*(M-l*t*t),-6*step**2*(t-M)
        D,E,F=(j.coeffs() for j in (D,E,F))
        # bound analytic first order system for (v,b/mu), b=v_r
        rad=-6*step
        lo=x-rad
        ff=1-2*M/lo
        mu=A('.007')+3/x
        bound=mu+2*abs(l)/ff+2*M/(lo**2*ff)+6*(1+M/lo)/(lo**2*ff*mu)
        tail=(rad*bound).exp()/ (5*6**n)
        assert ff>0
        def col(a0,a1):
            y=[C(a0),C(step*a1)]
            for j in range(n):
                y.append(-sum(((D[i+1]*(j+1-i)*(j-i) if i<3 else 0)+E[i]*(j+1-i)+(F[i-1] if 1<=i<=2 else 0))*y[j+1-i] for i in range(min(j+1,3)+1))/(D[0]*(j+1)*(j+2)))
            err=tail*(a0+a1/mu)
            return sum(y[:-1])+fuzz(err),sum(i*c for i,c in enumerate(y))/step+fuzz(mu*err)
        a,c=col(1,0)
        e,g=col(0,1)
        v,b=v*a+b*e,v*c+b*g
        x+=step
        count+=1
    k=(1-2*M/5).sqrt()
    h=(k*v+5*(k*b-l*v/k))/4
    print('vacuum steps',count,'h5',h.str(54),'j5',v.str(54),flush=True)
    assert abs(h-3411)<18 and abs(v+12574)<65 and v.rad()<A('1e-52')
    return h,v

def params(r):
    u=K*(r-1)**2/(r*r*r)
    d=2*K*(r-1)/(r*r*r)
    f=1-2*u
    return u,d,f,u/f
def coeff(r,lapse2,l,box=False):
    u,d,f,w=params(r)
    if box and not f.real>0:return None
    k=f.sqrt()
    p=(l*r)**2/lapse2
    g=p+w
    P=p+d*(1+4*w)-6*w*u
    Q=p+d*(1+2*w-w*w/2)-6*w*u
    det=P*Q+4*w*p
    if box and (g.contains(0) or det.contains(0)):return None
    t=2*k*(1-w)*w/g
    b=2*d/det
    T=1+p/4-b*w*(Q-p*w*(1+P/16))
    U=-b*w*t*(2*p+Q+p*(P-2*w)/4)
    V=4+2*d*w*((4-w)*p+(2+w)*w)/(g*g)+b*t*t*(w*Q+p*(4*w-P))
    fac=1/(r*k)
    return (1-w)/r+U*fac,T*fac,V*fac,-2/r-U*fac
def disk(x,ln,s,real=False):
    t=C(A(-s/2,s/2)) if real else fuzz(s)
    r=t+x
    if not r.real>0:return None
    u,d,f,w=params(r)
    if not f.real>0:return None
    da=w/r
    mat=coeff(r,(2*(ln+t*da)).exp(),z+fuzz(R),True)
    if mat is None:return None
    a,b,c,d=map(up,mat)
    return up(da), max((a+2*b).upper(),(c/2+d).upper())
def shot(l):
    h,j=vacuum(l)
    x=A(5)
    ln=(1-2*M/x).log()/2
    s=A(1)/32
    n=85
    ctx.cap=n+2
    errden=5*6**n
    count=0
    bound=A(0)
    while x>1:
        s=min(s*2,x-1)
        while True:
            out=disk(x,ln,6*s)
            if out and 6*s*out[1]<7:
                inner=disk(x,ln,s,True)
                if inner and s*inner[1]<A('.1'):break
            s/=2
            assert s>A('1e-16')
        bound+=s*inner[1]
        r=S([x,-s])
        loga=ln+(-s*params(r)[3]/r).integral()
        matrix=coeff(r,(2*loga).exp(),l)
        a,b,c,d=[(-s*m).coeffs() for m in matrix]
        H,J=[h],[j]
        for k in range(1,n+1):
            # triangular convolution, no numerical differentiation
            H.append(sum((a[k-i-1]*H[i]+b[k-i-1]*J[i]) for i in range(k))/k)
            J.append(sum((c[k-i-1]*H[i]+d[k-i-1]*J[i]) for i in range(k))/k)
        tail=(6*s*out[1]).exp()*(up(h)+up(j)/2)/errden
        h,j=sum(H)+fuzz(tail),sum(J)+fuzz(2*tail)
        ln=sum(loga.coeffs()[:n+1]).real+A(0,6*s*out[0]/errden)
        x-=s
        count+=1
        if count%500==0:print('shell',count,fmt(x),fmt(bound),fmt(h.rad()),flush=True)
    print('shell steps',count,'sup log amplification',fmt(bound),'alpha1',ln.exp().str(48))
    assert ln.exp()>A('.7') and bound<12
    a=hc=jc=C(1)
    p1=l*l/((2*ln).exp())
    assert abs(p1)<A('1e-4')
    for k in range(1,23):
        a*=p1/(2*k*(2*k+5))
        hc+=a*(k+2)/2
        jc+=a
    val=l*l*((hc+fuzz(A('1e-87')))*j-(jc+fuzz(A('1e-87')))*h)
    print('determinant',val.str(65),flush=True)
    return val,bound
def main():
    print('precision',ctx.prec,'center',z.str(45),flush=True)
    step=A('1e-26')
    a,q=shot(z)
    b,_=shot(z+step)
    slope=(b-a)/step
    print('secant',slope.str(36),'Newton center',(z-a/slope).str(50))
    assert abs(slope)>46000 and abs(a)<A('1e-38')
    # exterior sup from independent static supersolution, see the matching count in the paper
    M0=A('.0035')**2*6*10**6*q.exp()
    print('family bound',fmt(M0))
    def rem(t):return M0*(t/R)**2/(1-t/R)
    for n in [16,20,22,25,32,38,42]:
        s=A(10)**(-n)
        for move in [0,3,-4]:
            t=(2+abs(move))*s
            loss=(abs(a)+rem(t)+t*rem(step)/step)/(abs(slope)*s*(abs(move)-1 if move else 1))
            assert t<R and loss<1
            print('square 1e-%d shift %+d relative enclosure %s winding %d'%(n,move,fmt(loss),int(not move)))
if __name__=='__main__':main()
