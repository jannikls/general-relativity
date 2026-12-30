"""Independent calculation. Only consumes decimal data, never imports the authors' programs.
Calculation for python-flint 0.9.0. All thresholds are exact decimal strings or ratios."""
from flint import arb as R, arb_poly as P, arb_mat as Mat, arb_series as S, ctx, acb as C, acb_poly as Q, acb_mat as CM
from pathlib import Path
import sys
assert __debug__
ctx.threads=1
def order(n):
    global N
    N=n
    ctx.cap=n+1
def size(p):
    return sum(map(abs,p.coeffs()),R(0)).upper()
def pad(x,b):return x+R(0,b)
class W:
    """Truncated real Wiener algebra with an independent absolute tail."""
    def __init__(self,a,b=0):
        p=a if isinstance(a,P) else P([a])
        self.p=p.truncate(N+1)
        self.e=(R(b)+size(p.right_shift(N+1))).upper()
        self.mag=(size(self.p)+self.e).upper()
    def __add__(a,b):
        if not isinstance(b,W):b=W(b)
        return W(a.p+b.p,a.e+b.e)
    __radd__=__add__
    def __neg__(a):return W(-a.p,a.e)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,W):return W(a.p*b,a.e*abs(b))
        return W(a.p*b.p,a.e*b.mag+size(a.p)*b.e)
    __rmul__=__mul__
    def inv(a):
        gap=abs(a.p[0])-a.e-size(a.p.right_shift(1))
        assert gap>0,('gap',gap)
        i=P((S([1])/S(a.p.coeffs())).coeffs())
        return W(i,(size((a.p*i).right_shift(N+1))+a.e*size(i))/gap)
    def __truediv__(a,b):return a*b.inv() if isinstance(b,W) else a*(R(1)/b)
    def __rtruediv__(a,b):return a.inv()*b
def widen(p,eps):
    return W(P([pad(p[i],eps) for i in range(N+1)]),size(p.right_shift(N+1))+eps)
def ln(a,n,t):return (4*t*n-9*a-3)*(R(1)/6)
def cleared(a,n,t):
    # 6 A and 12 F from the radiation equations, without a pressure parameter
    return (1-a)*(2*(3+a)*t*n-9*(1+a)),(66*t-18)*(a+1)*n-36*(a+1)-4*t*n*n*((t-1)*(a+9)+4)
def roots(a):
    s=(a*(1+a)).sqrt()
    return (3*(1+a-s)/2,3*(1+a+s)/2)
def prep():
    ctx.prec=512
    data=Path('fields').read_text()
    assert data==Path('production').read_text()
    rows=data.splitlines()
    short=Path('atlas.hpp').read_text().splitlines()[1:]
    paths=[[0,2,3,4,5,7,10,14,20,28,40,52,64],[128,112,105,95,82,64],[128,144,151,161,175,195,222,260,300,340,370,392]]
    disks=[]; last=[]; loss=R(0)
    for path in paths:
        for j,(b,c) in enumerate(zip(path,path[1:])):
            i=len(disks)
            assert list(map(int,rows[3*i].split()))==[4*b,5*(c-b)]
            assert short[3*i]==rows[3*i]
            x=R(b)/128
            scale=R(6)/5 if i>=24 else R(1)
            h=5*(c-b)*scale/512
            end=4/(5*scale)
            fields=[]
            for k in (1,2):
                v=[R(z) for z in rows[3*i+k].split()]
                w=[R(z) for z in short[3*i+k].split()]
                assert (len(v),len(w))==(261,61)
                err=size(P(v)-P(w[:60]))+R('4.2e-78')
                assert err<w[-1] and err<R('4.84e-21')
                loss=max(loss,err.upper())
                fields.append(P([a*scale**m for m,a in enumerate(v)]))
            a,n=fields
            if i==0: inc=[-1-a[0],R(0)]
            elif not j:
                if i==12:sa=a[0]
                inc=[sa-a[0],roots(sa)[1]-n[0]]
            else:inc=[value-p[0] for value,p in zip(prev,fields)]
            prev=[p(end) for p in fields]
            z=P([0,1]);t=x+h*z
            l=ln(a,n,t)
            A,F=cleared(a,n,t)
            base=2*l*(1 if i==0 else t)
            factor=1 if i==0 else h*z
            da=6*base*z*a.derivative()-factor*A
            dn=12*base*z*n.derivative()-F if i in (12,17) else 12*base*(t-1)*z*n.derivative()-factor*F
            disks.append((x,h,end,a,n,inc,[size(da)/6,size(dn)/12]))
        last.append(prev)
    assert len(rows)==3*len(disks)==84
    print('short',loss.str(10),'long identical',len(disks))
    return disks,[v-w for v,w in zip(*last[:2])]
def jac(i,t,u,a,n):
    l=ln(a,n,t)
    A,F=cleared(a,n,t)
    # Differentiate the cleared equations first, then account for the speed
    Aa=(1-a)*(2*t*n-9)-(2*(3+a)*t*n-9*(1+a))
    An=2*(1-a)*(3+a)*t
    Fa=(66*t-18)*n-36-4*t*n*n*(t-1)
    Fn=(66*t-18)*(a+1)-8*t*n*((t-1)*(a+9)+4)
    d=(1/(2*l)) if i==0 else 1/(2*t*l)
    e=d if i in (12,17) else d/(t-1)
    f=W(1) if i==0 else u
    g=W(1) if i in (12,17) else f
    return [[f*d*(Aa+3*A/(2*l))/6,f*d*(An-2*t*A/(3*l))/6],
            [g*e*(Fa+3*F/(2*l))/12,g*e*(Fn-2*t*F/(3*l))/12]],(d.mag,e.mag)
def propagate(G,V,defect,step,r):
    # Preserve the signed direction and isolate local forcing from both incoming errors.
    # This avoids wrapping the old uncertainty again at every power series coefficient.
    M=[Mat([[e.p[j] for e in row] for row in G]) for j in range(N+1)]
    Id=Mat([[1,0],[0,1]])
    Y=[Mat([[V[0,0],0,1,0],[V[1,0],0,0,1]])]
    for j in range(1,N+1):
        H=Mat([[0,R(0,v),0,0] for v in defect])
        for h in range(1,j+1):H+=M[h]*Y[j-h]
        Y.append((Id*j-M[0]).solve(H))
    weight=7
    g=max(((row[0].mag+weight*row[1].mag)/w).upper() for row,w in zip(G,[1,weight]))
    assert g<R('0.4')*(N+1)
    vals=[]; err=R(0)
    for c in range(4):
        ps=[P([z[k,c] for z in Y]) for k in range(2)]
        bounds=[]
        for k,row in enumerate(G):
            prod=sum((e.p*p for e,p in zip(row,ps)),P([]))
            high=size(prod.right_shift(N+1))+sum(e.e*size(p) for e,p in zip(row,ps))
            bounds.append(((high+defect[k]*int(c==1))/(weight**k)).upper())
        rem=max(bounds)/(N+1-g)
        vals.append([pad(p(step),rem*(weight**k)*step**(N+1)) for k,p in enumerate(ps)])
        err+=max((size(p)+weight**k*rem).upper() for k,p in enumerate(ps))*[r,1,abs(V[0,1]),abs(V[1,1])][c]
    return Mat(vals).transpose()*Mat([[1,0],[0,1],[0,V[0,1]],[0,V[1,1]]]),err.upper(),(g/(N+1)).upper()
def integral(i,x,h,end,ap,np):
    order(185)
    tol=R('1e-72')
    a,n=widen(ap,tol),widen(np,tol)
    t=W(P([x,h]));l=ln(a,n,t)
    # Integrate the two logarithmic derivatives separately, remove l(0)=1 exactly
    if i: u=(1-l)/t
    else:
        p=1-l
        assert p.p[0].contains(0)
        u=W(p.p.right_shift(1)+P([0]*N+[R(0,p.e)]),p.e)/h
    v=(u+a*(1-a)/(3-t*a))/l
    return h*pad(v.p.integral()(end),v.e*end**(N+2)/(N+2))
def shooting(D,join):
    r=R('3e-79'); tol=R('1e-72')
    total=R(0); cols=[]; sizes=[]
    for i,(x,h,end,ap,np,inc,defects) in enumerate(D):
        order(42)
        if i==0:V=Mat([[0,inc[0]],[1,inc[1]]])
        elif i in (12,17):
            a=pad(D[12][3][0],r)
            slope=R(3)/2+3*(1+2*a)/(4*(a*(1+a)).sqrt())
            V=Mat([[1,inc[0]],[slope,inc[1]]])
        else:V+=Mat([[0,inc[0]],[0,inc[1]]])
        u=W(P([0,h]))
        G,f=jac(i,u+x,u,widen(ap,tol),widen(np,tol))
        V,size0,rate=propagate(G,V,[a*b for a,b in zip(defects,f)],end,r)
        print('disk',i,size0.str(11),rate.str(8))
        sizes.append(size0)
        assert size0<R('4.2e-78')
        if i<17:total+=integral(i,x,h,end,ap,np)*(1 if i<12 else -1)
        if i in (11,16):cols.append(V)
    c,s=cols
    J=Mat([[c[k,0],-s[k,0]] for k in range(2)])
    F=Mat([[c[k,1]-s[k,1]+join[k]] for k in range(2)])
    # Dyadic inverse of midpoint, fixed over the whole box
    A=Mat([[v.mid() for v in row] for row in J.inv().tolist()])
    assert abs(A.det())>0
    z=max(sum(abs(v) for v in row).upper() for row in (Mat([[1,0],[0,1]])-A*J).tolist())
    y=max(abs(v/r).upper() for v in (A*F).entries())
    print('shoot',z.str(10),y.str(10),'max',max(sizes).str(10))
    assert y<R('.09') and z<R('1e-6')
    dc=3*(1+pad(D[0][4][0],r))/4
    ys=4*total.exp()/3
    assert abs(dc-R('17.80264655551128703823443211355137128606'))<R('1e-38')
    assert abs(ys-R('0.65394548091315959701876384239318305568'))<R('1e-38')
    print('observables',dc.str(51),ys.str(51))
    a=pad(D[12][3][0],r)
    n0,n=roots(a)
    l=ln(a,n,R(1))
    assert ln(a,n0,R(1))<0<l
    k=l/(1-a)
    assert R('1.099')<k<R('1.100')
    print('sound roots',n0.str(16),n.str(16),'speed ratio',k.str(16),'index',((48*(1+a)-32*n)/(24*l)).str(16))
def hull(x,y):
    return ((x+y)/2)+R(0,abs(y-x)/2)
def rad(D,i,t):
    x,h,end,a,n,*_=D[i]
    w=(t-x)/h
    assert abs(w)<R('.82')
    return [pad(p(w),R('1e-72')) for p in (a,n)]
def continuation(D):
    # Taylor inclusion at a different step and a different order. Series coordinates are sigma.
    start=D[27][0]
    state=[start,*rad(D,27,start)]
    def flow(t,a,n):
        A,F=cleared(a,n,t)
        return [2*t*ln(a,n,t),A/6,F/(12*(t-1))]
    def jet(initial,m):
        c=[[r] for r in initial]
        for j in range(m):
            ctx.cap=j+1
            terms=flow(*[S(y) for y in c])
            for k,v in enumerate(terms):c[k].append(v[j]/(j+1))
        return c
    h=R(1)/250
    for j in range(275):
        box=[pad(a,R('.018')) for a in state]
        for k in range(4):
            rates=flow(*box)
            if not k:assert all(h*abs(f)<R('.018') for f in rates)
            box=[a+hull(R(0),h)*r for a,r in zip(state,rates)]
        t,a,n=box
        assert t>1 and 0<a<1 and t*a*a<3 and ln(a,n,t)>0 and flow(t,a,n)[1]>0
        state=[P(v+[w[-1]])(h) for v,w in zip(jet(state,15),jet(box,16))]
    t,a,n=state
    print('exterior',t.str(12),a.str(12),(t*a-3).str(10))
    assert t*a>3 and R('3.7308')<t<R('3.731')
def polars(D):
    rev=0;least=R(10)
    for i,(x,h,end,*_) in enumerate(D):
        for j in range(128):
            t=x+h*end*hull(R(j),R(j+1))/128
            a,n=rad(D,i,t)
            d=1-a;l=ln(a,n,t);H=(3+a)/(3*d)
            h0=3*d*((3+a)/2-(t-1)*n)/4
            Z=1+t*(2*h0*H-a*a)/3
            lst=[d,l,H,h0,Z,1-t*a/3,1-t*a*a/3,l/d,(3-t*a*a)/(l*(3-t*a))]
            least=min(least,*[v.lower() for v in lst])
            if a.contains(0):
                rev+=1
                assert cleared(a,n,t)[0]>0
            if not t>3:
                c=(1-t*n/3)/d
                assert R('.19')<c<R('.51') and Z>R('.75') and R(1)/3<d<R('2.001'),(i,j,c,d,Z)
    print('geometry',least.str(10),'reversal candidate panels',rev)
    assert least>R('.026') and rev and D[0][3][0]<0<D[12][3][0]
    for i,t in [(12,R(1)),(27,R(3))]:
        a,n=rad(D,i,t)
        alpha=(1-a)/ln(a,n,t)
        print('cone',t.str(3),'d/l',alpha.str(16),'polar trace at zero',(alpha-3*int(i==27)).str(12))
        assert alpha<1+3*int(i==27)
def jets(D):
    out=[]
    for x,h,end,a,n,*_ in D:
        tab=[]
        for p in (a,n):
            v=[p]
            for j in range(1,4):v.append(v[-1].derivative()*(1/(h*j)))
            tab.append(v)
        out.append((x,h,end,tab))
    return out
def local(tab,t,k):
    x,h,end,pair=tab
    w=(t-x)/h
    assert abs(w)<R('.82'),(x,h,t,w)
    ctx.cap=k
    return S([t,1]),*[S([pad(p(w),R('1e-72')*(6/abs(h))**j) for j,p in enumerate(v[:k])]) for v in pair]
def slope(f):return S([(j+1)*f[j+1] for j in range(ctx.cap-1)])
def axial(tables):
    # Full 260th order field input. Jets here are in t, not in relative t.
    worst=R(-10);cells=0
    def cell(tab,lo,hi,depth):
        nonlocal worst,cells
        if lo>3:return
        t,a,n=local(tab,hull(lo,hi),4)
        l=ln(a,n,t); d=1-a; H=(3+a)/(3*d)
        h=3*d*((3+a)/2-(t-1)*n)/4
        Z=1+t*(2*h*H-a*a)/3
        A=l/d; D=(1-t/3)*A/2
        x=(t[0]/3).sqrt() if t[0]>0 else R(0,(t[0].upper()/3).sqrt())
        def E(f):return 2*t*slope(f)
        def sign(u,v,k):
            nonlocal worst,cells
            j=hull(u,v)
            # B = x^2 P/J, V = x^2 P1/J, without absorbing A/2
            B=(Z+j*t*h*(R(2)/3-6*H)/3)/(2*l*d)
            if B[0]>0:
                F=E(D)+D*(E(B)/B-2)
                V=B+j*(F-E(F))
                if V[0]>0:
                    g=E(D)+2*F+D*(E(V)/V-2)
                    value=(g[0]+R('2.002')*x+D[0]*R('1e-8')).upper()
                    if value<R('-1e-8'):
                        cells+=1;worst=max(worst,value);return True
            if k==0:
                if depth==0:print("cell exhausted",u,v,B[0],V[0],value)
                return False
            mid=(u+v)/2
            return sign(u,mid,k-1) and sign(mid,v,k-1)
        if not sign(R(0),R(1)/6,7):
            assert depth>0,(lo,hi)
            mid=(lo+hi)/2
            cell(tab,lo,mid,depth-1);cell(tab,mid,hi,depth-1)
    for tab in tables:
        x,h,end,_=tab
        p,q=(x,x+h*end) if h>0 else (x+h*end,x)
        for i in range(256):
            cell(tab,p+(q-p)*i/256,p+(q-p)*(i+1)/256,10)
    print('axial maximum',worst.str(10),'accepted incl retries',cells)
    assert worst<R('-1e-8')
def riccati(tables):
    def bc(tab,T):
        t,a,n=local(tab,T,3)
        N=n*t; d=1-a
        c=(36-9*t*(d*d-4*d+8)+N*(12*a*a*t+9*a*(t+1)+15*t-45)
           +(1-t)*N*N*(4*a*a+8*a-10))/(18*d*d)
        return t,ln(a,n,t)/d,c
    kap=bc(tables[12],R(1))[1][0]
    def u(t):return (1+(2*kap-4)*t+3*t*t)/2
    om=R('7.8')
    sigma=R('1.001')
    def plus(v):return max(R(0),v.upper())
    b=None;num=0;son=0
    for i in [*range(12,17),*range(11,-1,-1)]:
        tab=tables[i]
        x,h,e,_=tab
        hi,lo=(x,x+h*e) if i>=12 else (x+h*e,x)
        width=hi.sqrt()-lo.sqrt()
        count=1+int(float(width)*8192)
        step=width/count
        for j in range(count):
            num+=1
            # The incoming value is from the right, so visit panels in descending order.
            bot=lo.sqrt()+step*(count-j-1)
            w=hull(bot,bot+step); T=w*w
            t,beta,c=bc(tab,T); U=u(t)
            G=(1-t)*beta; v=(1-t)*c
            assert beta[0]>0 and U[0]>0 and v[0]+16*T>0
            if T>R('.75'):
                if T>R('.985'):
                    z,f,_=bc(tab,hull(T,R(1)))
                    diff=f-u(z)
                    m=S([diff[1],diff[2]])
                else:m=(U-beta)/(1-t)
                H=(c+2*beta*(2*t*slope(U)-U))/t
                k=-(beta*slope(c)+c*m/t)/2
                K=c*H/4+(2*U-G)*k+2*t*beta*((1-t)*slope(k)-2*k)
                H=H*(1-t); scale=(1-T)**2
            else:
                if T<R('.003'):
                    z,f,d=bc(tab,hull(R(0),T))
                    r=u(z)-(1-z)*f
                    m=S([r[1],r[2]])
                    H=( (1-z)*(d-2*f*u(z)) )[1]+4*G[0]*U[1]
                else:
                    m=(U-G)/t
                    H=(v[0]-2*G[0]*U[0])/T+4*G[0]*U[1]
                k=-(G*slope(v)+v*m)/2
                K=v*H/4+(2*U-G)*k+2*t*G*slope(k)
                H=S([H]);scale=R(1)
            d=(T*om*om+max(R(0),(U[0]-sigma*w).lower())**2).lower()
            assert d>0
            E=((abs(K[0])+abs(k[0]*H[0]*T)/d.sqrt()+abs(T*scale*k[0]**2)/d)/d).upper()
            M=1/d
            if T>0:M=min(M,(1/(8*T*om*om)).upper())
            L=sigma+abs(w)*max((plus(-scale*k[0])/d).upper(),(plus(scale*k[0])*M).upper())
            z=plus(v[0]*(sigma*w-U[0]))
            if z>0:L+=z/(2*T*w*om*om)
            L=L.upper()
            if bot>R('.998'):
                son+=1
                assert E+L-2*w*beta[0]+scale/4<0
                b=((1-bot**2)**2/2).upper()
            else:
                assert b is not None
                # Smaller root of the implicit comparison quadratic, outward inflated.
                dt=(step/G[0]).upper()
                c0=(b+dt*scale*E).upper()
                c1=1-2*L*dt
                disc=c1*c1-4*c0*dt
                assert disc>0 and c1>0
                test=(2*c0/(c1+disc.sqrt())*R('1.0000001')).upper()
                b=(c0+dt*test*(test+2*L)).upper()
                assert b<test
    print('Riccati',num,son,b.str(11),'Re s >= -0.001')
    assert b<10 and son>0
def scalar(D):
    # Independent endpoint columns. Use real inputs, direct (non-exterior) sound seeds.
    def part(i,j,count):
        x,h,end,a,n,*_=D[i]
        move=P([j*end/count,end/count])
        a,n=[widen(p(move),R('1e-71')) for p in (a,n)]
        u=W(P([0,h*end/count]));t=x+h*move[0]+u
        l=ln(a,n,t);d=1-a;m=t*n-(3+a)/2
        h0=3*d*((3+a)/2-(t-1)*n)/4
        H=(3+a)/(3*d)
        f=(1 if i==0 else u/t)/(2*l)
        div=-1/(2*l*t) if i==12 else f/(1-t)
        def row(s,y,b,v):
            time=s*d
            y1=v-(time+a)*y-a*b/3
            w=y1+b+3*y
            P0=m*(w-R(2)*b/3-2*y)-time*b-2*(y1+time*y)
            Q0=n*(w+R(2)*b/3+2*y)-a*v+h0*((H-R(1)/3)*y+(H-1)*b/3)
            b1=div*(3*w+t*(Q0-time*v-P0))
            return [f*y1,b1,f*(P0-(l+a*t*n/3)*v)-b1]
        def mat(s):
            return list(zip(*[row(s,*[int(j==k) for k in range(3)]) for j in range(3)]))
        M=mat(0);Z=mat(1)
        return [[(v,w-v) for v,w in zip(row,r)] for row,r in zip(M,Z)]
    order(230)
    table=[(i,part(i,j,count)) for i in range(17) for count in [1 if i in (0,12) else 2] for j in range(count)]
    M=next(A for i,A in table if i==12)
    b0,b1=[M[1][1][i].p[0]-M[1][2][i].p[0] for i in range(2)]
    print('spherical sound',b0.str(16),b1.str(16))
    assert R('-.09011')<b0<R('-.09010') and R('-.90990')<b1<R('-.90989')
    def ev(s):
        I=Mat([[int(j==k) for k in range(3)] for j in range(3)])
        for i,A in table:
            p=[[a.p+s*b.p for a,b in row] for row in A]
            e=[[a.e+abs(s)*b.e for a,b in row] for row in A]
            L=max(sum(size(v)+u for v,u in zip(row,r)).upper() for row,r in zip(p,e))
            assert L<N+1
            U=[Mat([[v[j] for v in row] for row in p]) for j in range(N+1)]
            if i==0:V=Mat([[1],[-3],[2*s]])
            if i==12:
                a,b,c=U[0].tolist()[1]
                # kernel basis orthogonal to the untransformed compatibility row
                assert not b.contains(0)
                V=Mat([[1,0],[-a/b,-c/b],[0,1]])
            if i in (0,12):assert all(v.contains(0) for v in (U[0]*V).entries())
            terms=[V]
            for j in range(1,N+1):
                y=U[j]*V
                for m in range(1,j):y+=U[j-m]*terms[m]
                terms.append((j*I-U[0]).solve(y) if i in (0,12) else y/j)
            values=[]
            for col in range(V.ncols()):
                ps=[P([z[j,col] for z in terms]) for j in range(3)]
                charge=[]
                for row,r in zip(p,e):
                    prod=sum((u*v for u,v in zip(row,ps)),P([]))
                    charge.append((size(prod.right_shift(N+1))+sum(u*size(v) for u,v in zip(r,ps))).upper())
                err=max(charge)/(N+1-L)
                values.append([pad(q(1),err) for q in ps])
            V=Mat(values).transpose()
            if i==11:left=values[0]
        return Mat([left,*values]).det()
    center=R('2.810552548827147555808200835860600700151836568628105')
    h=R('9e-51')
    def pivot(center,r):
        b=M[1][1][0].p[0]+pad(center,r)*M[1][1][1].p[0]
        assert not b.contains(0)
        print('sonic pivot',b.str(10))
    pivot(center,h)
    pivot(R(1)/2,R('1e-10'))
    lo,hi=ev(center-h),ev(center+h)
    print('physical root signs',lo.str(14),hi.str(14))
    assert lo*hi<0
    assert abs(pad(center,h)-R('2.810552548827147555808200835860600700151836568628105'))<R('1e-50')
    gamma=1/pad(center,h)
    assert abs(gamma-R('0.35580192244308086478778287012629'))<R('1e-32')
    print('gamma',gamma.str(50))
    s0=R(1)/2
    zl,zh=ev(s0-R('1e-10')),ev(s0+R('1e-10'))
    assert zl*zh<0
    print('gauge signs',zl.str(9),zh.str(9))
def forced():
    # y = 3(sin u-u cos u)/u^3. Prove a nonzero third radial derivative on a fixed shell.
    u=hull(R(1)/4,R(1)/2)
    a=R(1); yy=R(0)
    for k in range(1,11):
        a=-a/(2*k*(2*k+3))
        if k>=2:yy+=a*(2*k)*(2*k-1)*(2*k-2)*u**(2*k-3)
    # ratio for absolute terms j>=10 at radius 1/2 is below 1/100
    tail=abs(a)*20*19*18/(R(2)**17*99)
    yy=pad(yy,tail)
    assert yy>R('.019')
    print('forced y3 lower',yy.lower().str(10),'interval 1/4 to 1/2')
def run():
    data,jump=prep()
    tabs=jets(data)
    for bits in (256,512):
        ctx.prec=bits
        print('BEGIN',bits)
        shooting(data,jump)
        polars(data)
        continuation(data)
        forced()
        scalar(data)
        riccati(tabs)
        axial(tabs)
        print('PASS independent',bits)
if __name__=='__main__':run()
