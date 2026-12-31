"""Polynomial sign certificates, exact rational witnesses and Arb dimension tests."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
import sys
from math import comb
from flint import fmpz_poly as Poly,fmpq as Q,arb as A,ctx
ctx.prec=int(sys.argv[1])
def positive(f,tag):
    v=[sum(f[j]*comb(f.degree()-j,k-j) for j in range(k+1)) for k in range(f.degree()+1)]
    assert min(v)>=0 and max(v)>0
    print(tag,'degree',f.degree(),'transformed',*v)
def polytest(n):
    t=Poly([0,1])
    b=1-t**(n+2); d=1-t**n
    a=b*d-t*(b.derivative()*d-b*d.derivative())
    l=d**2*(1-t**(n+1))
    c=(n+1)*b*d*(1-t**(n+1))-(1+t**(n+1))*a
    positive(b**(n+1)-d**(n+1)*(1+t**(n+1))**2,'edge')
    positive(a,'A')
    positive(c,'C')
    positive(a*a*c**(n-1)-n**(n-1)*l**(n+1),'strict')
def isolate(f,lo,hi):
    s=f(lo)
    assert s*f(hi)<0
    for _ in range(ctx.prec-20):
        mid=(lo+hi)/2
        y=f(mid)
        if not y:return A(mid)
        if s*y>0:lo=mid
        else:hi=mid
    return A((lo+hi)/2)+A(0,A((hi-lo)/2).upper())
def rn(n,t):
    B=(1-t**(n+2))/(1-t**n)
    U=t**(-n-1)+t**n
    u=n*(U-1/t-1)/(n*B*U-(n+2)*(1+t))
    q2=(t*u)**n*(1-B*u)
    def g(h):
        return (n-(n+2)*h*h*u-n*q2/(h*h*u)**n)/h
    assert 0<q2 and g(t)>0 and g(t)+g(Q(1))==0
    R=(1-(1+t**(n+1))*A(u).sqrt()**(n+1))/((n+1)*A(q2).sqrt())
    assert R<1 and (1-(1+t**(n+1))*A(u).sqrt()**(n+1))>0
    print('RN lukewarm t',t,'y2',u,'q2',q2,'ratio',R.str(24))
    return R
def mpdata(n,t,w):
    k=(n+2)//2; e=n+2-2*k
    u=(t**(2-e)-w**k)/(t**(2-e)-t*t*w**k)
    v=(w-t*t)/(1-w)
    def K(h):
        return k*h*(1-h*h*u)/(h*h+v)-Q(2-e,2)/h-e*h*u/2
    return u,v,K(t),K(Q(1))
def mp(n,t):
    k=(n+2)//2; e=n+2-2*k
    def f(w):
        _,_,a,b=mpdata(n,t,w)
        return a+b
    lo=t*t
    for j in range(1,1000):
        hi=t*t+(1-t*t)*j/1000
        if hi**k>=t**(2-e):break
        if f(lo)*f(hi)<0:break
        lo=hi
    assert hi**k<t**(2-e) and f(lo)*f(hi)<0
    w=isolate(f,lo,hi)
    u,v,H,C=mpdata(n,t,w)
    assert H>0 and C<0 and (H+C).contains(0) and v>0 and u>0 and u<1
    y=u.sqrt(); x=t*y; a2=u*v
    h=lambda r:r**(e-2)*(1-r*r)*((r*r+a2)/(1+a2))**k
    assert (h(x)-h(y)).contains(0)
    # D=5,6,7: no extra larger positive root (Descartes).
    r2=Q(2-e,n)*a2/(1+a2)**2
    flat=r2.sqrt()**(e-2)*(r2+a2/(1+a2)**2)**k
    me=(h(y)**n*flat).root(n+1)
    ratio=2*(1-h(y)*(y/(1-u)+x/(1-x*x)))/((n+1)*me)
    floor=Q(1,1) if e else Q(1,n+2)
    floor=floor/((n+1)*(A(2)**k*(n+2)/2).root(n+1))
    assert ratio<1 and ratio>floor
    print('MP lukewarm t',t,'w bracket',lo,hi,'w',w.str(21),'y2',u.str(21),'a2',a2.str(21),
          'ratio',ratio.str(24),'universal floor',floor.str(14))
    return ratio
def nariai(n):
    r=isolate(lambda x:(n+1)*Q(n+2,n)*x*x-n-2*x**(n+1),Q(1,4),Q(1))
    u=r*r
    assert Q(n*n,(n+1)*(n+2))<u and u<Q(n,n+2)
    R=(1-2*r**(n+1))/((n+1)*r**n*(1-Q(n+2,n)*u).sqrt())
    print('RN sharp u',u.str(32),'ratio',R.str(32),'coefficient',(2*A.pi()*R).str(32))
    return R
def four():
    n=0; warm=0
    for i in range(1,41):
        x=Q(i,100)
        for k in range(1,51):
            y=1+Q(k,2000)-x
            for eps in (0,-1,1):
                a2=(x+y)**2-1+Q(eps,10000)
                X=1+a2
                E=1-a2-x*x-y*y
                Q2=x*y*(E-x*y)-a2
                m=(x+y)*E/2
                hp=lambda r:2*r*(1-a2-2*r*r)-2*m
                if Q2<=0 or hp(x)<=0 or hp(y)>=0:continue
                for r in (x,y):assert (r*r+a2)*(1-r*r)+Q2==2*m*r
                D=(E/(2*X))**2
                j2=a2*m*m/X**4
                q2=Q2/X**2
                z=(x+y)**2-X
                assert D>0 and D-q2-j2/D==z*z/(4*X*X)
                assert m*m/X**4+j2==D*(1+z/X)
                assert hp(x)*(y*y+a2)+hp(y)*(x*x+a2)==(y-x)**2*(x+y)*z
                assert (D*D==q2*D+j2)==(eps==0)
                if eps:
                    assert 2*A(D)>A(q2)+(A(q2)**2+4*A(j2)).sqrt()
                else:warm+=1
                n+=1
    print('4D exact physical interior',n,'charged rotating equality',warm)
    assert warm>100
four()
for n in (2,3,4):
    print('D',n+3)
    polytest(n)
    r=nariai(n)
    rn(n,Q(1,2)); mp(n,Q(1,2))
    rleft,r2=[rn(n,t) for t in (Q(1,4),Q(3,4))]
    m1,m2=[mp(n,t) for t in (Q(1,4),Q(3,4))]
    assert r<r2 and r2<rleft and m2<m1
print('PASS',ctx.prec)
