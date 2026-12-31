from balls import *
# Level 1 = parameter tangent, 2 = spatial divided difference, 3 = mode.
class Pair:
    def __init__(self,a,b,l=1,t=None):self.a,self.b,self.l,self.t=a,b,l,t
    def make(self,a,b):return Pair(a,b,self.l,self.t)
    def __neg__(a):return a.make(-a.a,-a.b)
    def __add__(a,b):
        if isinstance(b,Pair):
            if a.l<b.l:return b+a
            if a.l==b.l:return a.make(a.a+b.a,a.b+b.b)
        return a.make(a.a+b,a.b)
    __radd__=__add__
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if isinstance(b,Pair):
            if a.l<b.l:return b*a
            if a.l==b.l:return a.make(a.a*b.a,a.b*b.val()+a.a*b.b)
        return a.make(a.a*b,a.b*b)
    __rmul__=__mul__
    def val(a):return a.a if a.t is None else a.a+a.b*a.t
    def __truediv__(a,b):
        if isinstance(b,Pair):
            if a.l<b.l:return b.__rtruediv__(a)
            if a.l==b.l:
                q=a.a/b.a
                return a.make(q,(a.b-q*b.b)/b.val())
        return a.make(a.a/b,a.b/b)
    def __rtruediv__(a,b):
        q=b/a.a
        return a.make(q,-q*a.b/a.val())
    def sqrt(a):
        s=a.a.sqrt()
        return a.make(s,a.b/(2*s))
def pack(y):return [Pair(a,b,3) for a,b in zip(y[:3],y[3:])] if len(y)>3 else y
def unpack(y):return [v.a for v in y]+[v.b for v in y] if isinstance(y[0],Pair) and y[0].l==3 else y

k=B(1)/3
g=1+k
c=k.sqrt()
def terms(x,y,L):
    z,b,u=pack(y)
    t=x*x
    v2=b*b*t
    w=u*t
    J=-w*g*b/z/(1-v2)
    H=w*g*(1+v2+b/z)/(1-v2)
    La=J
    D=z+b
    E=1+z*b*t
    a0=a1=0
    if L is not None:
        Ac=1+2*(w*(1+k*v2)/(1-v2)-J)
        da=Ac.b/(2*(Ac.a-L))
        La=Pair(J.a,J.b-da*L,3)
        H=Pair(H.a,H.b+da*L,3)
        m=b.b/(1-v2.a)
        n=(u.b/u.a-2*da)/g
        a0=Pair(0,-L*z.a*t*(m+k*b.a*n),3)
        a1=Pair(0,-L*z.a*(b.a*t*m+n),3)
    A=-H-b*z*t*J+2*k/g*(E*La+1)+a0
    F=-b*H-z*J-2*b+2/g*(D*La+b)+a1
    return z*(La-H),D,E,A,F
def rhs(x,y,L):
    z,b,u=pack(y)
    t=x*x
    dz,D,E,A,F=terms(x,y,L)
    den=D*D*t-k*E*E
    return unpack([dz,(1-b*b*t)*(A*D-k*E*F)/den-b,u*(g*(F*D*t-A*E)/den-2)])
def sonic_rhs(t,Y,y0,L):
    # t=1-x, y=y0+tY
    x=Pair(B(1),B(-1),2,t)
    y=[Pair(a,b,2,t) for a,b in zip(y0,Y)]
    dz,D,E,A,F=terms(x,y,L)
    def take(q,div=False):
        if q.l==3:return Pair(take(q.a,div),take(q.b,div),3)
        return q.b if div else q.val()
    p=take(A+F*x*c)/take(D*x+E*c)
    r=take(A-F*x*c,True)/take(D*x-E*c,True)
    _,b,u=pack([a+b*t for a,b in zip(y0,Y)])
    X=1-t
    f=unpack([take(dz),(1-b*b*X*X)*(p+r)/(2*X)-b,u*(g*(p-r)/(2*c)-2)])
    return [-a/X-b for a,b in zip(f,Y)]
def sonic(s,L=None,branch=1,split=None):
    y=[(c-s)/(1-c*s),s,2*c*(c-s)*(1+c*s)/(g*g*(1-s*s))]
    dz,D,E,A,F=terms(B(1),y,None)
    p=(A+c*F)/(D+c*E)
    def slope(r):return [-dz,s-(1-s*s)*(p+r)/2,y[2]*(2-g*(p-r)/(2*c))]
    def eq(r):
        x=Pair(B(1),B(-1),2)
        _,D,E,A,F=terms(x,[Pair(a,b,2) for a,b in zip(y,slope(r))],None)
        return (A-c*x*F-r*(x*D-c*E)).b
    a=eq(B(0))
    u,v=eq(B(1)),eq(B(-1))
    b=(u-v)/2
    h=(u+v)/2-a
    r=(-b+branch*((b*b-4*h*a).sqrt() if split is None else split))/(2*h)
    Y=slope(r)
    if L is None:return y,Y
    # sonic gauge: delta d_minus=0, amplitude delta b=1
    z1=(k-1)/((1-c*s)*(1-c*s))
    def reg(w1):
        _,_,_,a,f=terms(B(1),y+[z1,B(1),w1],L)
        return (a-c*f).b
    w1=-reg(B(0))/(reg(B(1))-reg(B(0)))
    y=y+[z1,B(1),w1]
    # dz fixed, and outgoing characteristic fixes a linear combination
    dz,D,E,A,F=terms(B(1),y,L)
    p=(A+c*F)/(D+c*E)
    def slope1(v):
        _,b,u=pack(y)
        R=Pair(r,v,3)
        return [-dz.b,(b-(1-b*b)*(p+R)/2).b,(u*(2-g*(p-R)/(2*c))).b]
    def e(v):return sonic_rhs(B(0),Y+slope1(v),y,L)[4]
    v=-e(B(0))/(e(B(1))-e(B(0)))
    return y,Y+slope1(v)
def centre(z,u,L=None,Z=None,U=None):
    y=[z,-2*z/(3*g),u]
    if L is None:return y
    return y+[Z,-(2*Z+L*z*U/u)/(3*g),U]
def integrate(y,outer,n,L=None,valid=False,verbose=False):
    if outer:
        y0,Y=y
        h=B(1)/32
        Y,models=step(lambda t,a:sonic_rhs(t,a,y0,L),B(0),h,Y,max(100,n) if valid else n,[1,1,2,512,512,1024][:len(Y)],validate=valid)
        if valid:physical(B(0),h,models,y0)
        y=[a+h*b for a,b in zip(y0,Y)]
        x=1-h
    else:
        x=B(0)
    while x!=B(5)/8:
        h= ( -min((1-x)/8,x-B(5)/8) if outer else
             min(B(5)/8-x,B(1)/32 if x==0 else min(x/4,B(1)/32)))
        if verbose:print('step',x.str(5),h.str(5),max(a.rad() for a in y).str(4),flush=True)
        y,models=step(lambda t,a:regular(t,a,L) if outer else rhs(t,a,L),x,h,y,n,[1,1,8,32,32,256][:len(y)],validate=valid)
        if valid:physical(x,h,models)
        x+=h
    return y

def regular(x,y,L):
    z,b,u=pack(y)
    dz,D,E,A,F=terms(x,y,L)
    p=(A+c*x*F)/(x*D+c*E)
    r=(A-c*x*F)/(x*D-c*E)
    return unpack([dz,(1-b*b*x*x)*(p+r)/(2*x)-b,u*(g*(p-r)/(2*c)-2)])

def physical(x,h,models,y0=None):
    for i in range(8):
        t=B(2*i+1,1)/16
        X=x+h*t
        y=[q.p(t)+B(0,q.e) for q in models[:3]]
        if y0 is not None:
            y=[a+X*b for a,b in zip(y0,y)]
            X=1-X
        z,b,u=y
        v2=(X*b)**2
        w=X**2*u
        A=1+2*w*((1+k*v2)+g*b/z)/(1-v2)
        assert z>0 and u>0 and 1>v2 and A>0 and X*z<1,(X,z,b,u,A)
        if k<B(1)/2:assert A<B('2.81'),(X,A)
