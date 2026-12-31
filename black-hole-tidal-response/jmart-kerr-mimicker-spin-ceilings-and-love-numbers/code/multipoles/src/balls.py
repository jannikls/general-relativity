"""Run in the same directory as the exact reduction output running.json."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import ctx,arb,fmpq
import flint,sys,platform,json,math
ctx.prec=int(sys.argv[1]);ctx.threads=1
print("worker",platform.machine(),"python-flint",flint.__version__,"bits",ctx.prec)
A=arb
def Q(a,b=1):return A(fmpq(a,b))
def show(*items):print(*(t.str(22) if isinstance(t,A) else t for t in items))
count=0
def check(test,*info):
    global count
    assert test,info
    count+=1
def equal(u,v):
    check((u-v).contains(0) and (u-v).rad()<A(2)**(-ctx.prec//3),u,v)
def root(fn,lo,hi,name):
    lo=A(str(lo)).mid();hi=A(str(hi)).mid()
    sign=1 if fn(hi)>0 else -1
    check(fn(lo)*sign<0 and fn(hi)*sign>0,name,fn(lo),fn(hi))
    for _ in range(ctx.prec-65):
        m=((lo+hi)/2).mid(); v=fn(m)*sign
        if v<0: lo=m
        elif v>0: hi=m
        else: raise ArithmeticError((name,v))
    box=lo.union(hi)
    check(fn(lo)*sign<0 and fn(hi)*sign>0 and box.rad()<A(2)**(70-ctx.prec),name)
    check(fn(box).is_finite() and fn(box).contains(0),name)
    print(name,"bracket",box.str(int((ctx.prec-63)*.30103)),"left sign",-sign,"right sign",sign)
    return box
def check_mom(M,J2,a,D,p):
    k=(D**2-a*a*M*M)/J2; s=4*D*D/J2; spin=J2.sqrt()/M**2
    equal(k,A(1));equal(s-4*k,4*(a*M)**2/J2)
    check(M>0 and J2>0 and s>4 and (k-1)**2+s>1)
    K=Q(8,45)*(1-Q(1,p*p))*(4-Q(1,p*p))*a**5
    equal(K/(spin*M)**5,Q(8,45)*(1-Q(1,p*p))*(4-Q(1,p*p))*((s-4*k)/4).sqrt()**5)
    show("M",M,"J²",J2,"M1",D,"chi",spin,"abs s2",s.sqrt(),"k22",-K/(2*M**5))
def exterior(B,Y,L,w,a,b):
    # T=(x+b)(D+Bx+Yy+L)-wx. Bound at y=±1 with x>=0.
    h=L-abs(Y); v=b*(b+B)+h-w
    show("T lower coeffs x^0..x^2",b*h,v,2*b+B)
    check(b>0 and a>0 and B>0 and h>0 and v>0,h,v)

table=json.load(open("running.json"))
s=A(3).sqrt()
def rk(z):
    q=2*s*z
    def at(k):return sum(A(fmpq(t))*q**i*s**j for i,j,t in table[k])
    g,h,j,B,Y,L=map(at,["g","h","j","b","Y","L"])
    return g,h,j,B,Y,L
def rkeq(z):
    g,h,j,B,Y,L=rk(z)
    return Y**2-4*B**2-4*j**2*h
def running():
    for lo,hi in [("0.487","0.488"),("0.554","0.555")]:
        z=root(rkeq,lo,hi,"corrected q/N")
        g,h,j,B,Y,L=rk(z); N=2*s
        equal(h,1-g*g)
        check(h>0 and 4-N-2+(N*z)**2/(N-3)>0 and 4+N-2>0)
        exterior(B/h,Y/h,L/h,j*j/(4*h),2,2)
        show("gamma",g)
        check_mom(B/(4*h*N),j*j/(4*h*N**4),2/N,Y/(4*h*N**2),2)
    for p,l,r in [(2,".7660",".7661"),(3,".8388",".8389")]:
        def old(m):
            c=((1-m*m)/(p*p-1)).sqrt();a=p*c
            return ((m+c)**2-a*a-1/(1-a*a))**2-16*c*c
        m=root(old,l,r,"Table 1 m/N p="+str(p))
        c=((1-m*m)/(p*p-1)).sqrt(); a=p*c
        label=(p+m-(p*p-1)*c)/2
        show("alpha/N",a,"ell/NK",label)
        if p==2:equal(label,2*(2*A.pi()/9).sin()**2)

def star(z,Qv=None,lab=None,p=2):
    b=1+z;s=1-z;a=p*b/2;n=(a*a-z).sqrt()
    if lab is not None:
        assert p==2
        t=2*(1-lab)*n
        Qv=((t-1-2*z)/(t+2+z)).root(3)
    q=Qv; E=b*b-4*a*a
    P=(1-q**3*z)**2; m=1-q**3*z*z; W=(1+q**3*z)**2-4*q**3*a*a
    f=1-q*q*z*z;g=1-q**4*z*z
    d=(1-q)*P*m
    B=s*f*P+4*q**2*n*n*(-2*(1-q)*z*(1-q**3*z)-s*g)
    Fx=q*B/d
    Fy=q*(-B*a*s+E*a*(f*P-4*q*q*n*n*g))/(2*n*d)
    F0=q*(B*b+E*(-(2-f)*P+4*q*q*n*n*(2-g)))/(2*d)
    Zx=(1+q)*W*s/((1-q)*P)
    Zy=(1+q)*W*a*(E-s*s)/(2*n*(1-q)*P)
    Z0=Zx*b/2+W*E*(1+q*q)/(2*(1-q)**2*P)
    G0=(1-q*q)*m*b*n+q*q*E*n*(1+q*z)
    G02=q*W*G0**2/((1-q)**3*P**2*m)
    w=q**3*E**2*W/((1-q)**3*P*m)
    L=Z0+F0+(Z0*F0-G02)/a**2
    label=p*(1+(b*(1+q**3*z)-2*a*a*(1+q**3))/(2*a*(1-q**3)*n))/2
    return Fx+Zx,Fy+Zy,L,w,a,b,q,Zx,Z0,Zy,label,m,W
def seq(z,**kw):
    B,Y,L,w,a,*_=star(z,**kw)
    return Y**2-a*a*(B*B+4*w)
def certify(z,**kw):
    B,Y,L,w,a,b,q,Zx,Z0,Zy,label,m,W=star(z,**kw)
    show("q",q.sqrt(),"ratio ell/N",label,"Z minima coeffs",Z0-abs(Zy),b+Zx)
    check(0<q and q<1 and m<0 and W<0 and w>0 and Z0>abs(Zy) and b+Zx>0 and 1-q**3*z>0)
    if 'lab' in kw: equal(label,kw['lab'])
    exterior(B,Y,L,w,a,b)
    check_mom(B/4,w*a*a/4,a,Y/4,kw.get("p",2))
def stars():
    for lo,hi in [("8.30","8.32"),("14.48","14.51")]:
        kw=dict(Qv=Q(1,4))
        z=root(lambda x:seq(x,**kw),lo,hi,"continuous HPS -r-")
        certify(z,**kw)
    for N,lo,hi in [(50,"8.30","8.50"),(44,"14","15")]:
        kw=dict(lab=-Q(1,N))
        z=root(lambda x:seq(x,**kw),lo,hi,"integer HPS (k,ell,N)=(2,-1,%s)"%N)
        certify(z,**kw)
    # A globally labelled orbifold outside the GRS auxiliary dipole restriction.
    B,Y,L,w,a,b,q,Zx,Z0,Zy,label,m,W=star(A(24),lab=-Q(1,40))
    check(0<q and q<1 and m<0 and W<0 and w>0 and Z0>abs(Zy) and b+Zx>0 and 1-q**3*24>0)
    exterior(B,Y,L,w,a,b)
    equal(label,-Q(1,40))
    check(abs(Y)>2*a*B)
    show("HPS (2,-1,40) z=24 q²",q,"abs M1/(p alpha M)",abs(Y)/(2*a*B))
def binary():
    def eq(t):return 9*t**10+6*t**8-104*t**6-240*t**4-48*t**2-32
    t=root(eq,"1.9","2","BPS t")
    R=9*t**4+24*t**2+4;V=3*t**5+16*t**3+12*t
    m=(R-V)/(4*R.sqrt());u=(R+V)/(4*R.sqrt())
    th=(3*t**4-4)/(2*R.sqrt());d=4/th
    equal(-4*m*u/th**2,A(1))
    check(m<0 and u>0 and th>0)
    M=m+u; J=th*d/2
    check_mom(M,J*J,d/2,(m-u)*d/2,1)
    show("d",d,"mixed tide",Q(1,4)*(d/M)**2*(J/M**2)**2)
def scalar():
    for l in range(13):
        for u in range(33):
            d=Q(2*l+1,2)
            v=(-d).gamma()*A(l+u+1).gamma()*A(u-l).rgamma()/(d.gamma()*A(2)**(2*l+1))
            k=Q(-u)
            for j in range(1,l+1):k*=(j*j-u*u)/A(4*j*j-1)
            equal(v,k)
            check(v.is_zero() if u<=l else abs(v)>0,l,u)
    print("429 gamma/product enclosures incl. exact zeros")
    check_mom(A(25),A(3900),A(2),A(-80),2)
    show("GRS normalized",16*(25/A(3900).sqrt())**5,"floor",Q(1,2)/A(3).sqrt()**5)
def scans():
    def report(name,values,target):
        low=min(values,key=lambda v:float(v[0].mid()))
        show(name,"count",len(values),"min",*low)
        for v in values:
            if v is not low:check(v[0]>low[0],name,low,v)
        check(abs(low[0]-A(target))<Q(1,10**7))
    vals=[]
    for i in range(481,565):
        z=Q(i,1000);g,h,j,B,Y,L=rk(z)
        if h>0:vals.append(((Y**2-4*B**2)/(4*j*j*h),z))
    report("RKTB",vals,"-0.33326309")
    for p,target in [(2,"-.33116439"),(3,"-.12477112"),(4,"-.066451963")]:
        vals=[]
        for i in range(2,20):
            q=Q(i,20)
            for k in range(1,60):
                z=(1+Q(k,60-k)**2)/q**3
                B,Y,L,w,a,b,*_=star(z,Qv=q*q,p=p)
                check(B>0 and w>0)
                vals.append(((Y**2-a*a*B**2)/(4*w*a*a),q,z))
        report("HPS k="+str(p),vals,target)
if __name__=="__main__":
    running();stars();binary();scalar();scans()
    print("PASS",count,"checks at",ctx.prec,"bits")
