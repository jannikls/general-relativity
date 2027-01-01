"""Finite-grid Arb enclosures for fixed templates, amplitude bound and Fisher.
All spins aligned. Model choices are those of reference. No fitting in this script."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import arb as R, arb_series as Jet, arb_mat as Mat, ctx
import sys,platform,json
from hashlib import sha256
from pathlib import Path
# This certificate is for the sealed nine cases only.
if sha256(Path('fits.txt').read_bytes()).hexdigest() != '5fb3b62f0fcaead514a21fb690049aa0521812a9a23bbd5ed18f6ac399299e6a':
    raise ValueError("unexpected fits.txt")
ctx.prec=int(sys.argv[1])
ctx.cap=2
ctx.threads=1
num=int(sys.argv[2])
pi=R.pi()
G=R('4.925491e-6')
B=R(589)/1500
J=R(3900).sqrt()
spin=J/625
# Basis v^k (ln v)^j, with v defined using the signal mass throughout
terms=[(-7,0),(-5,0),(-3,0),(-2,0),(-1,0),(0,0),(0,1),(1,0),(1,1),(2,0),(3,0),(3,1),(5,0)]
def unit(k,j=0): return [R(int((k,j)==p)) for p in terms]
def gr(eta,params,deriv=-1):
    # TaylorF2 subset used in the original comparison, as coefficient vectors.
    a,e,u,v=[Jet([x,int(deriv==i)]) for i,x in enumerate(params)]
    scale=(a/3 + (eta/e).log()/5).exp()
    d=(1-4*e).sqrt()
    s,h=(u+v)/2,(u-v)/2
    beta=((113-76*e)*s+113*d*h)/12
    sigma=(405-1600*e)*h*h/8+405*d*h*s/4+(405-20*e)*s*s/8
    gamma=(732985-679280*e-85680*e**2)*s/2268+d*(732985+35280*e)*h/2268
    A=(38645-5460*e)*pi/756-gamma
    D=-R(6848)/21
    p={(-5,0):R(1),(-3,0):(3715+4620*e)/756,(-2,0):4*beta-16*pi,
       (-1,0):R(15293365)/508032+27145*e/504+3085*e**2/72-sigma,
       (0,0):A,(0,1):3*A,
       (1,0):R(11583231236531)/4694215680-640*pi**2/3+D*(R.const_euler()+R(4).log())
          +e*(-R(15737765635)/3048192+2255*pi**2/12)+76055*e**2/1728-127825*e**3/1296,
       (1,1):D,(2,0):pi*(R(77096675)/254016+378515*e/1512-74045*e**2/756)}
    result=[]
    for k,j in terms:
        a=p.get((k,j),0)
        if j==0: a=a+p.get((k,1),0)*scale.log()
        result.append((3/(128*e)*scale**k*a)[int(deriv>=0)])
    return result

def shapes(e,X):
    c=3/(128*e)
    L2=-R(87616)/(3*25**5)
    L0=R(45457776)/(4075*3*25**5)
    sg=4*J**2*(R(16)/5)**2/25**6
    m4=(-R(135408)/625-(R(156)/25)**2)/25**4
    a={'linear_dip':(-7,0,-4*B/7),'heat25':(0,1,10*X**3*spin*(1+3*spin**2)/3),
       'heat35':(2,0,20*X**3*(spin+33*spin**3/16)),'heat40':(3,1,40*X**4/3),
       'S3':(2,0,440*X**3*J*1024/25**5),'M4':(3,1,-150*X**4*m4),
       'S2sq':(5,0,-(R(60763)/84+44*X)*X**4*sg),
       'Love':(5,0,-6*X**4*((4+33*(1-X))*L2+11*(1-X)*L0))}
    ans={k:[c*b*t for t in unit(i,j)] for k,(i,j,b) in a.items()}
    ans['heat']=[sum(z) for z in zip(*(ans[k] for k in ('heat25','heat35','heat40')))]
    ans['neutral_sum']=[sum(z) for z in zip(*(ans[k] for k in ('heat','S3','M4','S2sq','Love')))]
    return ans
def psd(d,f):
    if d=='LVK':
        x=f/215
        return x**R('-4.14')-5*x**-2+111*(1-x**2+x**4/2)/(1+x**2/2)
    if d=='ET':
        y=f/100
        return (R('2.39e-27')*y**R('-15.64')+R('.349')*y**R('-2.145')+R('1.76')*y**R('-.12')+R('.409')*y**R('1.1'))**2
    x=f/R('.01909')
    op=R('1.5e-11')**2*(1+(R('.002')/f)**4)
    acc=R('3e-15')**2*(1+(R('.0004')/f)**2)*(1+(f/R('.008'))**4)
    return (op+2*(1+x.cos()**2)*acc/(2*pi*f)**4)*(1+R('.6')*x**2)
def primitives(y):
    # J_k = integral from 0 to y of t^k/(1+B t^2) dt
    j=[(B.sqrt()*y).atan()/B.sqrt(),(1+B*y*y).log()/(2*B)]
    for k in range(2,10): j.append((y**(k-1)/(k-1)-j[k-2])/B)
    return j
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def show(x):
    assert x.is_finite() and (x.rel_accuracy_bits()>=42 or abs(x)<R('1e-36')),x
    return x.str(12)
def threshold(f): return 3/(1-f*f).sqrt()
def source(row):
    _,d,m1,m2,old,a,t,u,v=row.split()
    m1,m2,old,a,t,u,v=map(R,(m1,m2,old,a,t,u,v))
    m=(m1+m2)*G
    X=m1/(m1+m2)
    e=X*(1-X)
    mc=m*e**R('.6')
    hi=1/(6*R(6).sqrt()*pi*m)
    lo=R(20) if d=='LVK' else R(3)
    if d=='LISA':
        lo=max(R('.0001'),(hi**(-R(8)/3)+4*31500000*256*pi**(R(8)/3)*mc**(R(5)/3)/5)**(-R(3)/8))
    assert lo<hi
    ref=[R(0),e,spin,R('.1')]
    fit=[a,1/(4+t.exp()),u.tanh(),v.tanh()]
    diff=[s-z for s,z in zip(gr(e,ref),gr(e,fit))]
    momkeys=sorted(set((a+b,c+d) for a,c in terms for b,d in terms))
    moms={key:R(0) for key in momkeys}
    data=[]
    top=primitives(R(6).sqrt())
    width=(hi/lo).log()
    for i in range(num):
        f=lo*(width*(2*i+1)/(2*num)).exp()
        vel=(pi*m*f)**(R(1)/3)
        y=1/vel
        wt=y**4/psd(d,f)
        assert wt>0
        amp=1/(1+B*y*y).sqrt()
        lv=vel.log()
        pw={k:vel**k for k in range(-14,11)}
        lg=[R(1),lv,lv*lv]
        for k,j in momkeys: moms[k,j]+=wt*pw[k]*lg[j]
        js=primitives(y)
        delta=-5*B/(16*e)*(js[6]-top[6]-pw[3]*(js[9]-top[9]))
        phase=delta+sum(c*pw[k]*lg[j] for c,(k,j) in zip(diff,terms))
        data.append((wt,amp,f/hi,phase))
    # The nuisance span includes time and phase and four analytic derivatives.
    gram=Mat([[moms[a+b,c+d]/moms[0,0] for b,d in terms] for a,c in terms])
    design=[unit(0),unit(3)]+[gr(e,ref,j) for j in range(4)]
    patterns=shapes(e,X)
    vhi=1/R(6).sqrt()
    end=[vhi**k*vhi.log()**j for k,j in terms]
    fish={key:[show(dot(x,end))] for key,x in patterns.items()}
    for n in (2,6):
        T=Mat(design[:n])
        P=T*gram
        Q=gram-P.transpose()*(P*T.transpose()).inv()*P
        for key,x in patterns.items():
            w=Mat([x])
            rms2=(w*Q*w.transpose())[0,0]
            assert rms2>0
            fish[key].append(show(3/rms2.sqrt()))
    counts=dict(det=d,masses=[float(m1),float(m2)],band=[show(lo),show(hi)],fisher=fish)
    y0=(pi*m*lo)**(-R(1)/3)
    counts['dip_start']=show(B*y0**2)
    counts['time_ratio']=show(8*(primitives(y0)[7]-top[7])/(y0**8-6**4))
    if m2==10: return counts
    s0,s1,s2,p0,p1,signal=[sum(r) for r in zip(*[(w*a,w*a*f,w*a*f*f,w*a*p,w*a*p*f,w*a*a) for w,a,f,p in data])]
    slope=(s0*p1-p0*s1)/(s0*s2-s1*s1)
    shift=(p0-slope*s1)/s0
    re,im=R(0),R(0)
    for wt,amp,f,phase in data:
        sin,cos=(phase-shift-slope*f).sin_cos()
        re+=wt*amp*cos
        im+=wt*amp*sin
    norm=(signal*moms[0,0]).sqrt()
    match=(re*re+im*im).sqrt()/norm
    ceiling=s0/norm
    assert 0<match<ceiling<1
    counts.update(fit={k:show(v) for k,v in dict(old_ff=old,mc_ratio=a.exp(),eta=fit[1],
        chi1=fit[2],chi2=fit[3],fit_isco=hi*(fit[1]/e)**R('.6')/a.exp(),ff=match,ff_cap=ceiling,
        snr=threshold(match),snr_cap=threshold(ceiling),slope=slope,intercept=shift).items()})
    return counts

print(json.dumps(dict(bits=ctx.prec,n=num,host='replay',threads=ctx.threads)),flush=True)
for line in open('fits.txt'):
    print(json.dumps(source(line)),flush=True)
