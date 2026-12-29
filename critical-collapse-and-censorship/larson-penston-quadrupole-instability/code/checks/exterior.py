"""Interval recheck of the unbounded region. Python-FLINT complex balls.
Compute the flow and BOTH tangents on complex-frequency rectangles.
Order of coordinates: K, B+.353K, C, P, J. All given decimals via integers.
"""
from flint import arb,acb,ctx
ctx.threads=1
def box(a,b,d=1000):return arb(a).union(arb(b))/d
def r(a):return arb(a)/1000
class Diff:
    __slots__=('v','q','s')
    def __init__(self,v,q=0,s=0):self.v,self.q,self.s=v,q,s
    def __neg__(self):return Diff(-self.v,-self.q,-self.s)
    def __add__(self,b):
        if isinstance(b,Diff):return Diff(self.v+b.v,self.q+b.q,self.s+b.s)
        return Diff(self.v+b,self.q,self.s)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        if isinstance(b,Diff):return Diff(self.v*b.v,self.q*b.v+self.v*b.q,self.s*b.v+self.v*b.s)
        return Diff(self.v*b,self.q*b,self.s*b)
    __rmul__=__mul__
    def __truediv__(self,b):
        if isinstance(b,Diff):
            v=self.v/b.v
            return Diff(v,(self.q-v*b.q)/b.v,(self.s-v*b.s)/b.v)
        return Diff(self.v/b,self.q/b,self.s/b)
def test(th,light,imag=2):
    unit=box(-1,1,1)
    u=Diff(th*th/4096,unit*26/100000)
    X=Diff(light,unit)
    a=Diff(-th*box(46,56),unit*r(32))
    d=Diff(box(7,12,1),unit*r(120))
    s=Diff(acb(box(351,354),unit*r(imag)),0,1)
    q=X*u
    g=1+q
    F=(1+q*a)/g
    H=(1+q*a)/(1-a)
    h=u*d
    m=u*(2*F-g*d/(1-a))/(1-u)
    N=2*F+m
    n=u*N
    L=1-a+m-q*N
    t=1-X
    da=m-q*a*a*N
    dd=d*(-2*q*a*(1+2*F)-m*(g+2*q*a))
    faces=[abs((t*da/L).q)+abs(a.v)-(2+t.v)*r(32),
           abs((t*dd/L).q)-r(240),2*u.v-(2+2*t.v)*arb(26)/100000]
    da=da-a*L
    # Differentiate the mass constraint
    dN=(2*q*da/g-g*u*(dd-2*L*d+d*da/(1-a))/(1-a)-2*L*n)/(1-u)
    b=s*(1-a)
    w=q*a*N-1
    v=L+a*(q*N-1)
    twist=(L+w)*m-2*q*da/g+(1-q)*dN-q*a*(q*N-1)*N
    metric=2*h*H-a*a
    Z=1+X*metric
    T=b*(b+v)-s*da
    c=r(353)
    # Construct by input columns with M=J-C. Keep coefficients factored.
    V=4*a+q*(m+2*a)
    E=u*6*Z+2*q*(a*(2*m+a)-2*h)-2*metric
    delta=m-a
    W=4*(h*(3*H-1)-q*N*n+a*delta)
    # Entries for k, normal k, chi, normal chi, shift before changing basis.
    transport=[-2*n,Diff(0),-2*n*X,Diff(-1),-b-2*m]
    sound=[V*b+T+E,V+2*b+v-u*(N+2+w),X*(g*a*b+E)-2*g*Z,g*X*a+q-1,2*(g*(1+q*N)*a-(1-q)*m)]
    wave=[W+4*delta*b,4*delta,4*Z+X*(W+3*m*b+T),2-w-5*q*N+X*(3*m+2*b+v)+t,-2*(2*q*N*m-2*delta+twist)]
    def basis(line):
        k,B,C,M,P=line
        return [k-B*c,B,C-M,P,M]
    ak=[t*(2*L-c),t,Diff(0),Diff(0),Diff(0)]
    ab=basis([t*((2*L if i==1 else 0)-(e+2*q*a*transport[i])/(1-u)) for i,e in enumerate(sound)])
    ap=basis([t*e for e in transport])
    ap[3]=ap[3]+t*L
    aj=basis([e-2*delta*p for e,p in zip(wave,transport)])
    aj[0]=4*(h*(3*H-1)-q*N*n+delta*(a+b-c+n))
    ac=[Diff(0),Diff(0),-t,Diff(0),t]
    R=[[e/L for e in row] for row in [ak,[e+c0*c for e,c0 in zip(ab,ak)],ac,ap,aj]]
    widths=[r(3)+r(20)*th*th,r(4)+r(76)*th,r(133),r(3)+r(85)*th]
    speed=[r(40)*th*th,r(76)*th,arb(0),r(85)*th]
    p0=list(map(r,[880,1080,2300,440]))
    dp=[r(i)*th for i in [1500,2900,2700,1300]]
    I=range(4)
    gap=R[4][4].v.real-sum(widths[k]*abs(R[k][4].v) for k in I)
    def outside(i,h,ht):
        off=sum(h[k]*abs(R[k][i].v) for k in I if k!=i)
        return (R[i][i].v.real-gap)*h[i]+off-t.v*ht[i]
    faces.extend(outside(i,widths,speed)+abs(R[4][i].v) for i in I)
    for attr,h,dh,penalty in [('q',[p0[k]+dp[k] for k in I],dp,2),('s',list(map(r,[500,500,900,500])),[0]*4,0)]:
        def force(i):
            return sum(w*abs(getattr(row[i],attr)) for w,row in zip(widths+[1],R))
        diag=force(4)+sum(h[k]*abs(R[k][4].v) for k in I)
        for i in I:faces.append(outside(i,h,dh)+penalty*h[i]+force(i)+widths[i]*diag)
    return [v.upper() for v in faces]
def run(m=40,n=80):
    ctx.prec=145
    mx=[arb(-999)]*15
    for i in range(m):
        for j in range(n):
            vals=test(box(i,i+1,m),box(j,j+1,n))
            mx=[a if a>b else b for a,b in zip(mx,vals)]
    print('Exterior upper bounds',m,n,' '.join('%.7g'%float(a) for a in mx))
    if len(mx)!=15 or not all(a<0 for a in mx):raise ValueError('exterior')
    print('PASS complex row, scaled background and row tangents, frequency tangent')
if __name__=='__main__':run()
