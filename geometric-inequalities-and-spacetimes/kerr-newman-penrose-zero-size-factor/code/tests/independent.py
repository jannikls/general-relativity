"""Remote only. Reconstruct the strengthened certificate from the integers only."""
if not __debug__:raise SystemExit("Assertions required")
import flint,json
from flint import fmpq as Q,arb as A,ctx
from bisect import bisect_right
from collections import Counter
ctx.threads=1
def r(a,b=1):return A(Q(a,b))
def posbern(f,n):
    # Reconstruct Bernstein coefficients via the endpoints and interior
    # evaluations. n=2 or 3. Split by de Casteljau when needed.
    a,b=f(r(0)),f(r(1))
    if n==2: row=[a,2*f(r(1,2))-(a+b)/2,b]
    else:
        u=27*f(r(1,3))-8*a-b
        v=27*f(r(2,3))-a-8*b
        row=[a,(2*u-v)/18,(2*v-u)/18,b]
    def visit(c,d):
        assert c[0]>0 and c[-1]>0 and d<30,c
        if all(y>0 for y in c):return 1
        left,right=[c[0]],[c[-1]]
        while len(c)>1:
            c=[(x+y)/2 for x,y in zip(c,c[1:])]
            left.append(c[0]);right.insert(0,c[-1])
        return visit(left,d+1)+visit(right,d+1)
    return visit(row,0)
def profiles():
    data=json.load(open('weights/full.json'))
    X=data['x']
    assert X[0]==3000 and X[-1]==60000000 and all(type(x)==int for x in X)
    logs=[r(x,10**6).log() for x in X]
    dl=[b-a for a,b in zip(logs,logs[1:])]
    assert all(w>0 for w in dl)
    U=r(13,125); rows=[];cost=A(0); shear=A(100); bs=0
    for k,s,_,raw in data['rows']:
        assert len(raw)==len(dl) and all(type(x)==int and x>0 for x in raw+[s]) and type(k)==int
        slopes=[r(x,10**9) for x in raw]
        H=[r(1,500000)];C=[A(0)];peak=[]
        for p,w in reversed(list(zip(slopes,dl))):
            a=1+8*U*H[0]
            # smaller root of 2U²c²+(4Up-a)c+2p²
            d=a*(a-8*U*p)
            assert d>0
            c=(4*p*p/(a-4*U*p+d.sqrt())).max(2*p*p)*r(100001,100000)
            val=p+U*c
            assert c-2*p*p>0 and a*c-2*val*val>0
            peak.insert(0,val);H.insert(0,H[0]+p*w);C.insert(0,C[0]+c*w)
        cost=cost.max(C[0]*4/3)
        rows.append((r(k,1000),r(s,10**6),H,C,peak,[(2*p).sqrt() for p in slopes]))
    assert len(rows)==25 and rows[0][0]==0 and rows[-1][0]>r(3399,1000) and cost<r(403,1000)
    for row,(a,l,h,c,p,_),(b,m,g,d,q,_) in zip(data["rows"],rows,rows[1:]):
        assert a<b and l>m
        sharp=row[0]>=1260
        if not sharp:assert b<r(1261,1000)
        rate=r(5,4) if sharp else r(2)
        for i in range(len(X)):
            bound=((h[i]-g[i])+U*(c[i]-d[i]).max(A(0))).max(A(0))*rate*b/(b-a)
            for ii in [i-1,i]:
                if 0<=ii<len(dl):
                    shear=shear.min(2*h[i].min(g[i])-bound-U*p[ii].max(q[ii])**2)
        R=r(67,100)
        def Z(t):return a*(1-t)+b*t
        def J(t):return ((1-t)*l*(R+a).sqrt()+t*m*(R+b).sqrt())**2
        def Y(t):return (1-t)*h[0]+t*g[0]
        bs+=posbern(lambda t:2-J(t),2)
        bs+=posbern(lambda t:r(193,100)*(R+Z(t))-J(t)*(1+r(13,20)*Z(t)),3)
        bs+=posbern(lambda t:2*(J(t)-2*Y(t)*(R+Z(t)))*(1+r(101,200)*Z(t))-3*r(64015,100000)*(R+Z(t)),3)
    assert shear>0
    print('cells',len(dl),'x',len(rows),'Bernstein pieces',bs,'cost max',cost.str(14),'shear slack',shear.str(12))
    # Divide by F and use the complementary integral measured back from F.
    def slack(F,t,tail=False):
        f=r(F,10**6)
        def rem(x):
            if x==F:return A(0)
            a=r(x,F)
            return f*(a.acos()-a*((1-a)*(1+a)).sqrt())/2
        pts=X[:bisect_right(X,t)]
        if pts[-1]!=t:pts.append(t)
        V=list(map(rem,pts))
        I=[v-w for v,w in zip(V,V[1:])]
        assert all(i>0 for i in I)
        out=A(1000)
        for z,s,_,_,_,K in rows:
            y=sum((x*k for x,k in zip(I,K)),A(0))
            out=out.min(y+(0 if tail else 1/f)-s*(1+z/(2*f*f)).sqrt())
        return out
    end=X[-1]
    tail=slack(end,end,True)
    assert tail>0
    stack=[(550000,end)]
    count=0;least=A(100)
    while stack:
        l,h=stack.pop()
        v=slack(h,l)
        if v>0:v=v.min(slack(l,l))
        if v>0:least=least.min(v);count+=1
        else:
            assert h-l>1
            m=l+max(1,(h-l)*2//5)
            stack.extend([(l,m),(m,h)])
    print('radii',count,'least divided slack',least.str(10),'tail slack',tail.str(10))
def cover():
    # Entirely rational over z and t=j². Test BKS by squaring 2 sqrt(d) >= 1+d-4*allowance.
    c=Q(739,2000); T=Q(12803,20000); S=Q(594,625)**2
    beta=Q(101,200)*8/3;loss=Q(403,1000)*3/7
    V=Q(64,625);B=Q(193,25)**2;pi2=Q(493,50)
    assert A.pi()**2>pi2>B*V and V<Q(13,125)
    e=beta*3/5;f=loss+T*beta*Q(1,100)*3/7*B/(15*(1-B*V/pi2))
    t0=T*(1-e/100)-f*V
    assert t0>Q(613,1000) and t0*t0>Q(101,100)*f and e*101<100
    bins=[]
    for i in range(24):
        l,h=Q(i,24),Q(i+1,24)
        bins.append((h**3-l**3,3*(h**5-l**5)/5,3*(h**7-l**7)/7))
    n=Counter();depth=0
    stack=[(a,b,u,v,0) for a,b in [(Q(0),Q(1,100)),(Q(1,100),Q(1))] for u,v in [(Q(0),V),(V,Q(1,4))]]
    while stack:
        a,b,u,v,d=stack.pop()
        p=a*a+4*u;w=((1+a)/2)**2
        if p>1:n['outside']+=1;continue
        L=min((1-T)*u,(1-S)*(w+u),(1-(1+b)*c-c*c*v)*u)
        m=1+p-4*L
        if m<=0 or 4*p>=m*m:n['BKS']+=1;continue
        if v<=V:
            k=min(Q(1),Q(26,15)*a)
            D=B*v/(15*((1+k)**2-B*v/pi2))
            top=8*b*(1+D)/3
            if top<Q(3399,1000) and (top<Q(63,50) or D<Q(1,3)):
                # Underestimate each rational summand by truncating after 20 decimal places.
                scale=10**20
                J=Q(sum((scale*y*y/(y+beta*b*(x+D*z))).floor() for y,x,z in bins),scale)
                C=T*J-loss*v
                L=(1+a)*C+C*C*u
                if C>=c and (L>=T or b<=Q(1,100)) and (S-L)*v<=(1-S)*w:
                    n['flow']+=1;continue
        assert d<36,(a,b,u,v)
        depth=max(depth,d+1)
        if b-a>4*(v-u):
            k=(a+b)/2
            stack.extend([(a,k,u,v,d+1),(k,b,u,v,d+1)])
        else:
            k=(u+v)/2
            stack.extend([(a,b,u,k,d+1),(a,b,k,v,d+1)])
    print('rational cover in z,j²',dict(n),'depth',depth,'corner',A(t0).str(14))
def minimum():
    # h(z)=arctan(sqrt(2z))/sqrt(2z), use pi/4 addition near z=1/2.
    # derivative sign from (3+z)h - 2 - (1+z)/(1+2z).
    def h(z):
        u=(2*z).sqrt()
        return (A.pi()/4+((u-1)/(u+1)).atan())/u
    def g(z):return 3*(1+z)*(1-h(z))/(2*z)
    def sign(z):return (3+z)*h(z)-2-(1+z)/(1+2*z)
    a=r(1,2);b=r(9,16)
    for _ in range(132):
        y=(a+b)/2
        if sign(y)>0:b=y
        else:assert sign(y)<0;a=y
    assert sign(a)<0<sign(b)
    z=a.union(b);G=g(z)
    assert G>r(9656619264667,10**13) and G<r(9656619264668,10**13) and g(A(1))<1
    print('z',z.str(36),'q',z.sqrt().str(36),'G',G.str(36))
    assert 400**3*1000**3<325**3*50000**2 and G-r(400,2600**2)>r(9656,10000)
    assert 4*(r(236,25)+88+r(3,25**4))<400 and 1-r(400,625)<r(64015,100000)
    assert 8*36/(45*(1-r(36,986)))<8
    print('spin loss ratio upper', (4*(r(236,25)+88+r(3,25**4))).str(13))
print(flint.__version__,flint.__FLINT_VERSION__)
for prec in (256,512):
    ctx.prec=prec
    minimum();cover();profiles()
    print('independent PASS',prec)
