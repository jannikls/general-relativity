"""One rationalized distance. No use of any of the archived regional maps or integrands."""
from flint import fmpq as Q,ctx,acb,arb,acb_series
from math import comb
from functools import cache
import json,sys
if not __debug__:raise SystemExit(2)
ctx.prec=int(sys.argv[1])
ctx.threads=1
ctx.cap=118
q=Q(1,3)
tables=[]
for family in ('dist','alt'):
    terms={}
    for (i,j,b,d),a in json.load(open('boundary/data/c3_'+family+'.json')):
        for k in range(b+1):
            key=(i,2*j,b-k+d,k+d)
            terms[key]=terms.get(key,0)+Q(int(a)*comb(b,k),2**40)
    tables.append(terms)
def square(f):
    if isinstance(f,acb_series):return f.sqrt()
    if not f.real>0:raise ValueError()
    return f.sqrt()
def weights(z,y):
    B=1-y*y
    X=1+q*y*z+B*z*z*Q(2,9)
    V=1-B*z*z*Q(2,9)
    U=square(V*V+4*q*y*z*X)
    R0=X+y*z;R3=X-y*z
    right=(V+(U+R3)/2)/2
    return X,U,V,right*(U+X+q*y*z)/(2*U),right*(U+(R0+V)/2)/(2*U)
# z=2/(x-y/3+R2); X=z*x, U=z*RLeft,V=z*R2. Differentiate at frozen z before substituting.
def evaluate(z,y):
    X,U,V,M,N=weights(z,y)
    B=1-y*y;A=X*X-z*z; H=X*X-z*z*y*y
    c=z*y*q;d=z*z*y; e=z*X*q
    @cache
    def angular(j):
        a=y**j
        b=j*y**(j-1) if j else 0
        g=j*(j-1)*y**(j-2) if j else 0
        return B*a,B*b-2*y*a,B*g-4*y*b-2*a
    @cache
    def radial(p,b):
        u=U**b/X**p
        dx=b*(X+c)/U**2
        dy=b*(d+e)/U**2
        L=p*(p+1)*A/X**2-2*p+b*(b+1)*H/U**2-2*p*A*dx/X
        return u,dx-p/X,dy,L
    @cache
    def correction(i,j,b,k):
        p=2*i+2+b+k
        u,g,h,L=radial(p,b)
        f,fy,fyy=angular(j)
        factor=z**(4+2*i)*u
        val=factor*y**j*V**k
        lap=V**(k+1)*(L*f+B*fyy+(2*B*h-2*y)*fy)
        if k:
            lap+=k*V**(k-1)*((k+1)*H*f+2*(A*(X-c)*g*f+B*(d-e)*(fy+h*f)))
        return val,factor*lap
    ans=[]
    for table,kap,G in zip(tables,[Q(4,9),Q(14,27)],(M,N)):
        P=X*X+(kap-1)*z*z
        L=V*(4*H+kap*z*z*(4*y*y-2*B))
        for key,a in table.items():
            f,g=correction(*key)
            P+=a*f;L+=a*g
        Z=4*G*P-L
        ans.extend([B*P*Z,B*Z*Z/(4*G)])
    return ans
@cache
def nodes(n):
    return [((1+x)/2,w/2) for x,w in (arb.legendre_p_root(n,j,weight=True) for j in range(n))]
def outer():
    # uniform on |z|=1/4 for real y. Exact polynomial degree bound in y per z order.
    N=104
    a=Q(1,8)
    total=[arb(0) for _ in range(4)]
    for y,w in nodes(60):
        for j,h in enumerate(evaluate(acb_series([0,1]),acb(y))):
            assert all(h[i].contains(0) for i in [0,1,2,3,5]),(j,[h[i] for i in range(7)])
            assert h.prec>=N
            val=-h[4].real*(1/a+q*y)
            for k in range(6,N):val+=h[k].real*a**(k-5)/(k-5)
            total[j]+=val*w
    # analytic estimates on closed disk proved in report, numerator <=10^13
    err=arb(10**13)*2**(-N+1)*8**5/(N-5)
    print('outer',total,'error',err)
    return [v+arb(0,err) for v in total]
def mapbox(x,t,side):
    if side==0:
        y=q*t
        Z=Q(3,2)/(1-y)
        dy=q
    else:
        y=q+2*q*t
        Z=3/(1+y)
        dy=2*q
    return (Z-Q(1,8))*x+Q(1,8),y,dy*(Z-Q(1,8))
def verify(x,t,side):
    try:
        z,y,jac=mapbox(x,t,side)
        X,U,V,M,N=weights(z,y)
        return bool(abs(z)>Q(1,20) and abs(z)<4 and abs(y)<2 and abs(jac)<6 and abs(X)>Q(1,3) and abs(X)<6 and abs(U)>Q(1,3) and abs(U)<6 and abs(V)<6 and abs(M)>Q(1,10) and abs(N)>Q(1,10) and abs(M)<100 and abs(N)<100)
    except (ValueError,ZeroDivisionError):return False
def cover(side,a,b,c,d,depth=0):
    rho=Q(2)
    A=(rho+1/rho)/4;B=(rho-1/rho)/4
    h=b-a;k=d-c
    def test(axis,x,y,r,s,level):
        Z=acb(arb(x,r*Q(10001,10000)),arb(0,h*B*Q(10001,10000))) if axis==0 else acb(arb(x,r*Q(10001,10000)))
        T=acb(arb(y,s*Q(10001,10000)),arb(0,k*B*Q(10001,10000))) if axis else acb(arb(y,s*Q(10001,10000)))
        if verify(Z,T,side):return True
        if not level:return False
        return all(test(axis,x+i*r/2,y+j*s/2,r/2,s/2,level-1) for i in (-1,1) for j in (-1,1))
    if all(test(i,(a+b)/2,(c+d)/2,h*(A if i==0 else Q(1,2)),k*(A if i else Q(1,2)),3) for i in [0,1]):
        yield side,a,b,c,d
        return
    assert depth<18
    axis=depth%2
    if axis:
        for i in [c,(c+d)/2]:yield from cover(side,a,b,i,i+k/2,depth+1)
    else:
        for i in [a,(a+b)/2]:yield from cover(side,i,i+h/2,c,d,depth+1)
def integrate(box,n):
    side,a,b,c,d=box
    total=[arb(0) for _ in range(4)]
    for x,w in nodes(n):
        for y,g in nodes(n):
            z,t,jac=mapbox(acb(a+x*(b-a)),acb(c+y*(d-c)),side)
            scale=jac/z**6*w*g*(b-a)*(d-c)
            for j,h in enumerate(evaluate(z,t)):total[j]+=(scale*h).real
    return total
boxes=list(cover(0,Q(0),Q(1),Q(0),Q(1)))+list(cover(1,Q(0),Q(1),Q(0),Q(1)))
print('boxes',len(boxes))
if len(sys.argv)>2 and sys.argv[2]=='count':
    print(boxes[:8]);print(outer());sys.exit()
n=114
if len(sys.argv)>2:
    worker,count=map(int,sys.argv[2:])
    for j in range(worker,len(boxes),count):
        result=integrate(boxes[j],n)
        print(j,boxes[j],result,flush=True)
        json.dump([z.str(55) for z in result],open('part'+str(j),'w'))
    sys.exit()
total=outer()
for i in range(len(boxes)):
    for j,x in enumerate(json.load(open('part'+str(i)))):total[j]+=arb(x)
err=arb(32)*10**49/2**(2*n)
print('inner error per integral',err)
for i,l,h in [(0,147681139,147681678),(2,454789882,454790865)]:
    lo=-3*(total[i]+arb(0,err))/8
    gap=3*(total[i+1]+arb(0,err))/8
    print(i,lo,gap,lo+gap)
    assert gap>0 and lo>Q(l,10**11) and lo+gap<Q(h,10**11)
