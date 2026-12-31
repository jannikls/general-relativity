"""Fresh uniform tail bounds. Requires python-flint. No package source/log imports."""
from flint import arb as A, acb as C, ctx
ctx.prec=148
pi=A.pi()
def top(x): return x.upper()
def bot(x): return x.lower()
def up(x): return x.upper().str(8)
def around(x,y): return A(x).union(A(y))
def mesh(a,d):
    global H,N,dx,Z,U
    N=112
    dx=2*pi/N
    height=(A('2.70')/d.mid()).log()
    H=height.cosh()
    co=[(2*pi*j/N).cos() for j in range(N+1)]
    Z=[C(H*co[j],height.sinh()*(dx*j).sin()) for j in range(N)]
    U=[]
    for j in range(N):
        U.append([(H+2)/(2*(H-max(top(t*co[j]),top(t*co[j+1])))**2) for t in (1,-1)])
def trace(l,m,lo,hi):
    # Optimize the spectral lower bound over the entire reciprocal slab.
    # Use adverse a also in the minimizer to remove dependence issues.
    aa=top(a)
    v=top(2*aa/l/(l+1))
    v=min(hi,max(lo,v))
    E=bot(l*(l+1)*v*v-4*aa*v-aa*aa-A('1e-36'))
    def coeff(u):
        s=(2-m*a*u)/d
        return s,4*d*C(1,u),(C(s+2,-2*u)**2+u*u/4),(C(s-2,2*u)**2+u*u/4)
    def pot(u):
        s,b,p,q=coeff(u)
        return [7-E-u*u/4+z*(b+z*d*d)-p/(2-2*z)-q/(2+2*z) for z in Z]
    k=[A(max(.2,float(abs(p).mid()))**.5) for p in pot((lo+hi)/2)]
    assert min(k)>0
    chord=(hi-lo)**2/4*(A(1)/4+((2*a/d)**2+A(17)/4)/(H-1))
    ans=[]
    for u in (lo,hi):
        s,b,p,q=coeff(u)
        diff=[abs(t*t+z)**2 for t,z in zip(k,pot(u))]
        G=A(0)
        for i in range(N):
            j=(i+1)%N
            slope=((k[j]-k[i])/dx)**2
            def ep(h): return top((diff[h]+u*u*slope).sqrt()/(2*k[h]))
            L,R=ep(i),ep(j)
            M=2*slope+abs(b)*H+d*d*(4*H*H-2)+abs(p)*U[i][0]+abs(q)*U[i][1]
            G+=dx*((L+R)/2+(abs((L-R)*(k[i]-k[j]))/6+dx*dx*M/24+chord/2)/min(k[i],k[j]))
        ans.extend([top(G-2*pi*s),top(-2*pi*s)])
    return max(ans)
def high(l,m,W):
    n=32
    assert pi*(W-m*om)>kap and pi*(2*(1+d)*W-m*a)>d
    total=0
    for j in range(1,n+1):
        r=trace(l,m,(j-1)/(n*W),j/(n*W))
        x=W*n/j
        # Exact integral of polynomial majorant times exponential.
        assert r*x < -4
        poly=[8*13*l*l*2*om,8*13*(l*l+4*l*om),8*13*(2*l+2*om),8*13] if l<24 else [0]*4+[31200]
        t=0
        for h,c in enumerate(poly):
            t=(x**h+h*t)/(-r)
            total+=c*t*(x*r).exp()*f
    return top(total)
def price(l,m,w,v,h):
    # simple joint ceiling, no optimized angular formula
    p=around(w,v)-m*om
    z=bot(abs(p))
    b=z/(pi*z/kap).sinh() if z>0 else kap/pi
    c=a*v
    n=A(2*l+1)
    g=(n*n+(c*c+4*c)**2)*(pi/(2*n)+((l*(l+1)+4*c+n+A(1)/4).sqrt()+A(1)/2)/(n*n))
    return top(f*g*(v-w)*16*((abs(p)+kap/pi)*(-h).exp()+b*(-h/2).exp()))
def low(l,m,V):
    if V==0:return A(0)
    if l<=4 and m==2:
        s=(2*around(0,V)-2*a)/d
        E=(l+A(1)/2)**2-4*a*V-(a*V)**2-8*V**2-2*d*V
        x=(1/(2*d*V)).log()
        assert E>6 and E-(A(15)/4)/x.cosh()**2-4*abs(s)/x.cosh()>5
        # transfer from Z=2 then down to zero, with independent discretization
        out=[]
        for sig,st in [(1,A(1)/32),(-1,A(8).sqrt())]:
            b=st*A(-2).exp()
            y,z=4*b,3*b
            h=x/320
            for i in reversed(range(320)):
                t=h*around(i,i+1)
                q=1/t.cosh()
                r=max(A(1),bot(E-1+(s*s-A(15)/4)*q*q+sig*4*s*q*t.tanh())).sqrt()
                c=(r*h).cosh()
                g=(r*h).sinh()
                y,z=c*y+g*z/r,c*z+g*r*y
            out.append((y,z))
        B=bot(pi*s+((out[0][0]*out[1][1]+out[1][0]*out[0][1])/2).log())
        assert B>1
        return price(l,m,0,V,B)
    ans=0
    for j in range(120):
        w,v=V*j/120,V*(j+1)/120
        b=((l+A(1)/2)**2-8-4*a*v-(15+a*a)*v*v/2).sqrt()
        assert b>A('2.5') and 4*b>d*v,(l,m,v,b)
        # use independent lower endpoints for linear and logarithmic terms
        h=bot(((1-4/b**2).sqrt()*(2*b-1)*(2*b-3)/(2*b+1)/(2*b+3)).log()+(2*pi/d-d)*w-pi*m*a/d+2*b*((4*b/d/v).log()-1))
        assert h>1,(l,m,v,h)
        ans+=price(l,m,w,v,h)
    return top(ans)
def far(m):
    l=A(24)
    assert (l+A('.5'))**2-8-a*l-(15+a*a)*l*l/32>A('.36')*l*l
    assert 1-A('.36')-(15+a*a)/32>0 and 1-a>0
    b=A('.6')*l
    assert (1-4/b**2).sqrt()*(2*b-1)*(2*b-3)/(2*b+1)/(2*b+3)>A('.1')
    s=A('1.2')*(2*(2*pi/d-d)/d).log()
    h=s*l-pi*m*a/d-A(10).log()
    ratio=(25/l)**4*(-s/2).exp()
    assert h>1 and ratio<1 and kap<1 and 2*om<3
    return top(f*13*(5*l/4)**2*l/4*16*(l/4+5)*(-h/2).exp()/(1-ratio))
def cover(l,m,near):
    if l==24:return A(0),A(6)
    if m==2:
        if near:
            W=([360,360,360,310,310,260,260,210]+[210]*14)[l-2]
            start=[10,70,200,5500,23000,43000,71000,110000][l-2] if l<=9 else W*1000
        else:
            W=[640,640,560,560,480,480,410,370][l-2] if l<=9 else 300
            start=[550,550,850,50000,106000,150000,210000,275000][l-2] if l<=9 else W*1000
    else:
        W=140 if near or l>3 else 220
        start=[0,0,50000,110000][l-2] if l<=5 else W*1000
    return A(start)/100000,A(W)/100
if __name__=='__main__':
    for near in (True,False):
        a=A('0.949211779505 +/- 0.00000000010') if near else A('0.8')
        d=(1-a*a).sqrt()
        kap=d/(2*(1-d))
        om=(1+d)/(2*a)
        f=1/(8*pi*pi*(1-d)*kap**2)
        mesh(a,d)
        hi=lo=A(0)
        print("UNIFORM",a.str(20))
        for m in (2,-2):
            for l in range(2,25):
                V,W=cover(l,m,near)
                h=high(l,m,W)
                r=low(l,m,V) if l<24 else far(m)
                hi+=h
                lo+=r
                print(l,m,float(V),float(W),up(r),up(h),flush=True)
        l=A(21)
        w=2*om+A('.01')
        assert w<3 and (l+A('.5'))**2-8-4*a*w-(15+a*a)*w*w/2>(A('.9')*l)**2
        assert A('3.6')*l>16*A(1).exp()*w*d and pi*(2*(w-A('.02'))-2*a)/d>w*d
        r=16**(-A('.9'))
        s=13*(l+3)**2*64*A(10).sqrt()*r**21/(1-r*(25/A(24))**2)
        print('SOFT raw density omitted',up(s),'shift radius',up(s/(2*pi*d)))
        print('BUDGET',near,up(lo),up(hi),up(lo+hi))
