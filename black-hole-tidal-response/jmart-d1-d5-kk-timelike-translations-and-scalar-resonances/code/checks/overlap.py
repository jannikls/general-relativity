if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Independent continuous overlap integral in v/v_hi, using closed primitives
and a direct scalar TaylorF2 implementation. No imports from the package."""
from flint import arb as R, acb as C, arb_series as Taylor, ctx
import re
ctx.prec=256
ctx.threads=1
ctx.cap=3
pi=R.pi()
I=C(0,1)
B=R(589)/1500
chi=R(3900).sqrt()/625
scale=R(6).sqrt()
def need(x,*info):
    if not x: raise ValueError(info)
def phase(v,lv,e,u,w):
    s,h,d=(u+w)/2,(u-w)/2,(1-4*e).sqrt()
    beta=(113*(s+d*h)-76*e*s)/12
    sigma=(R(405)/8-200*e)*h*h+405*d*h*s/4+(R(405)/8-5*e/2)*s*s
    gamma=(R(732985)/2268-24260*e/81-340*e**2/9)*s+d*(R(732985)/2268+140*e/9)*h
    p2=R(3715)/756+55*e/9
    p3=4*beta-16*pi
    p4=R(15293365)/508032+27145*e/504+3085*e**2/72-sigma
    p5=(pi*(R(38645)/756-65*e/9)-gamma)*(1+3*lv)
    p6=(R(11583231236531)/4694215680-640*pi*pi/3-6848*(R.const_euler()+R(4).log()+lv)/21
        +e*(-R(15737765635)/3048192+2255*pi*pi/12)+76055*e**2/1728-127825*e**3/1296)
    p7=pi*(R(77096675)/254016+378515*e/1512-74045*e*e/756)
    return 3*(1+v**2*(p2+v*(p3+v*(p4+v*(p5+v*(p6+v*p7))))))/(128*e*v**5)
def primitives(y,analytic):
    if isinstance(y,C):
        p=(1+I*y*B.sqrt()).log(analytic=analytic)
        q=(1-I*y*B.sqrt()).log(analytic=analytic)
        angle=(p-q)/(2*I)
        log=(1+B*y*y).log(analytic=analytic)
    else:
        angle=(y*B.sqrt()).atan()
        log=(1+B*y*y).log()
    return (y**5/(5*B)-y**3/(3*B**2)+y/B**3-angle/(B**3*B.sqrt()),
            y**8/(8*B)-y**6/(6*B**2)+y**4/(4*B**3)-y**2/(2*B**4)+log/(2*B**5))
h6,h9=primitives(scale,False)
def noise(d,f,lf):
    if d=='LVK':
        x=(f/215)**2
        return (-R('4.14')*(lf-R(215).log())).exp()-5/x+111*(1-x+x*x/2)/(1+x/2)
    if d=='ET':
        y=lf-R(100).log()
        return (R('2.39e-27')*(-R('15.64')*y).exp()+R('.349')*(-R('2.145')*y).exp()+R('1.76')*(-R('.12')*y).exp()+R('.409')*(R('1.1')*y).exp())**2
    need(d=='LISA')
    x=f/R('.01909')
    return (R('2.25e-22')*(1+(R('.002')/f)**4)+18*R('1e-30')*(1+x.cos()**2)*(1+(R('.0004')/f)**2)*(1+(f/R('.008'))**4)/(2*pi*f)**4)*(1+R('.6')*x*x)
bounds={('LVK',37,35):('46.983','46.985'),('LVK',20,6):('25.588','26.162'),('LVK',10,1.4):('11.191','18.637'),('ET',30,3):('9.174','20.145'),('LISA',1e6,1e5):('25.226','31.603'),('LISA',1e6,1e4):('9.824','30.554')}
ref={}
for line in open('logs/setC-512.continuous').readlines()[1:-1]:
    d,a,b=line.split()[:3]
    ref[d,float(a),float(b)]=[R(x) for x in re.findall(r'\[[^\]]+\]',line)]
for line in open('data/fits.txt'):
    _,d,m1,m2,old,a,t,u,v=line.split()
    key=d,float(m1),float(m2)
    if key not in bounds: continue
    m1,m2,a,t,u,v=map(R,(m1,m2,a,t,u,v))
    m=(m1+m2)*R('4.925491e-6')
    e=m1*m2/(m1+m2)**2
    ratio=a.exp()
    ef=1/(4+t.exp())
    scalev=(ratio*(e/ef)**(R(3)/5))**(R(1)/3)
    fitted=(ef,u.tanh(),v.tanh())
    signal=(e,chi,R('.1'))
    hi=1/(6*scale*pi*m)
    lo=R({'LVK':'20','ET':'3','LISA':'.0001'}[d])
    if d=='LISA':
        lo=max(lo,(hi**(-R(8)/3)+126000000*256*pi**(R(8)/3)*m**(R(5)/3)*e/5)**(-R(3)/8))
    x0=(lo/hi)**(R(1)/3)
    cut=1/scalev
    slope=ref[key][0].mid()
    def curvature(x):
        V=Taylor([x/scale,1])
        W=scalev*V
        sig=phase(V,V.log(),*signal)
        tmp=phase(W,W.log(),*fitted)
        def ratio(P):
            return (2*V**2*P[2]-2*V*P[1])[0]*128*e*V[0]**5/120
        return ratio(sig)-B/(B+V[0]**2),ratio(tmp)
    low=curvature(x0); high=curvature(R(1))
    need(all(x>0 for x in low) and all(x<0 for x in high))
    zeros=[]
    for j in [0,1]:
        left,right=x0,R(1)
        for k in range(50):
            mid=(left+right)/2
            val=curvature(mid)[j]
            need(val>0 or val<0)
            if val>0: left=mid
            else: right=mid
        zeros.append(hi*left.union(right)**3)
    nf=noise(d,hi,hi.log())
    def evaluate(x,an,kind):
        lx=x.log(analytic=an)
        f=hi*x**3
        w=nf/(x**5*noise(d,f,hi.log()+3*lx))
        amp=x/(x*x+6*B).sqrt(analytic=an)
        if kind<3: return w*amp**kind
        V=x/scale
        W=V*scalev
        p,q=primitives(1/V,an)
        corr=-5*B/(16*e)*(p-h6-V**3*(q-h9))
        phi=phase(V,lx-scale.log(),*signal)-phase(W,lx-scale.log()+scalev.log(),*fitted)+corr-slope*x**3
        return w*amp*(I*phi).exp()
    def integral(k,stop=R(1)):
        z=C.integral(lambda x,an:evaluate(x,an,k),x0,stop,rel_tol=R('1e-15'),abs_tol=R('1e-15'),deg_limit=128,eval_limit=500000)
        need(z.is_finite() and (k==3 or (z.real>0 and 0 in z.imag)),k,z)
        return z if k==3 else z.real
    one,shared,power,z=map(integral,range(4))
    den=(one*power).sqrt()
    trial,cap=abs(z)/den,shared/den
    lower,upper=[3/(1-f**2).sqrt() for f in (trial,cap)]
    need(9<lower<upper<47 and R('2.985')<ratio<R('4.373') and 0<cut<1)
    allowed=bounds.pop(key)
    need(R(allowed[0])<lower and upper<R(allowed[1]))
    need(all(x.overlaps(y) for x,y in zip((trial,cap,lower,upper),ref[key][1:],strict=True)))
    need(cut<x0 or cut>x0)
    cutoff=R(0) if cut<x0 else (integral(2,cut)/power).sqrt()
    def out(label,*vals): print(label,*[a.str(12) for a in vals],flush=True)
    print(key)
    out('ratio, band, cutoff Hz, retained power sqrt',ratio,lo,hi,hi*cut**3,cutoff)
    out('curves low, high, sign brackets Hz',*low,*high,*zeros)
    out('trial cap lower upper',trial,cap,lower,upper)
need(not bounds)
print('PASS independent overlaps')
