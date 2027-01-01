"""Rigorous Taylor coefficients at t=1 for all p=s in a covering. No input tables."""
import sys
from flint import arb as B,arb_series as Series,ctx,fmpq
from common import finish
bits=int(sys.argv[1])
assert bits in [256,512]
ctx.prec=bits
ctx.cap=5
ctx.threads=1
N=(bits+30)//3+1
coeff=[B((-1)**n*(n+1)*(n+2))/((2*n+1)*(2*n+5)) for n in range(N)]
def kerr(s): return 8*s**3+10*s**2+2*s-1
lo,hi=fmpq(218782,10**6),fmpq(218783,10**6)
assert kerr(lo)<0<kerr(hi)
for _ in range(bits):
    mid=(lo+hi)/2
    if kerr(mid)<0: lo=mid
    else: hi=mid
def ball(l,h):
    return B(B((l+h)/2),B((h-l)/2))
def root(s):
    d=(1+2*s+2*s*s)*kerr(s)
    b=4*s*(6*s*s+8*s+3)
    a=4*s*s*(4*s+3)
    return -2*d/(b+(b*b+4*a*d).sqrt())
def evaluate(s,x):
    y=(s-x)*(s+x)
    assert 0<s and s<B(22)/100 and abs(y)<B(1)/20 and x>-B(1)/1000 and x<B(17)/100
    # t = S_geom / S_geom,c = 1+h ; d = pressure fractional variation
    t=Series([1,1],prec=5)
    b=t+x+s*t*t
    m=((b*b+y*(1+s*t))/t).sqrt()/2
    # Intersect the loose sqrt evaluation with exact critical simplifications.
    g1=1+4*s+2*s*x+2*s*s
    m1=g1/(8*m[0])
    tight=Series([m[0],m1,0,0,s*s/(8*m[0])],prec=5)
    assert all(tight[j].overlaps(m[j]) for j in range(5))
    m=tight
    md=s*(2*b*t+y)/(8*m)
    mdd=(s*s/4-md[0]**2)/m[0]
    assert 0 in m[2] and 0 in m[3] and m[4]>0 and md[2]>0 and m[1]>0 and md[0]>0
    assert (m[4]/m[1]).overlaps(s*s/(1+4*s+2*x*s+2*s*s))
    u=y/(b*b)
    w=1+(1+s*t)*u
    scale=(1+u)**3/(t*t*t.sqrt()*w.sqrt())
    # Horner evaluation and derivative for the pressure variation
    val=Series([coeff[-1]],prec=5)
    der=B(0)
    for cj in coeff[-2::-1]:
        der=der*u[0]+val[0]
        val=val*u+cj
    ud=-2*s*u[0]/b[0]
    wd=s*u[0]+(1+s)*ud
    Hd=-scale[0]*((3*ud/(1+u[0])-wd/(2*w[0]))*val[0]+der*ud)
    # |h|,|d|<=1/8: Re b>.874, |u|<1/12, |scale|<3. Tail <4*8^-N.
    def tail(j): return B(0,B(4)*B(8)**(j-N))
    H=[v+tail(j) for j,v in enumerate([(-scale*val)[j] for j in range(4)])]
    Hd+=tail(1)
    dp=-H[2]/md[2]
    dt=(H[1]+md[1]*dp)/m[1]
    ds=-(H[3]+md[3]*dp)/(4*m[4])
    dv=(Hd+mdd*dp+md[1]*ds)/(3*md[0])
    ratio=dp+dv-dt
    TL=dt-dp/2
    K=s*m[0]/(6*md[0])
    classical=3*s*(2*md[0]/s).root(3)/(4*m[1])
    vals=dict(P=dp,T=dt,minus_v=-dv,minus_R=-ratio,minus_TL=-TL,
       bare_EM=K*89/5+ratio*x*x*137/60,bare_nu=K*181/10+ratio*x*x*283/120,
       K=K,R0=classical,quartic=m[4]/m[1],Mhh_d=2*md[2],Mhhhh=24*m[4],
       minus_dlogPhi= -H[1]/H[0]-1)
    for name,value in vals.items():
        assert value.is_finite() and value>0,(name,value,s,x)
    return vals,[d*x*x for d in [dp,dt,ds,dv,ratio,TL]]
def rep(x): return x.str(bits//4)
def metric(s,x):
    # Independent formula at separated interior points. Differentiate the
    # arctangent primitive in metric variables instead of summing kappa.
    y=s*s-x*x
    t=Series([1,1],prec=5)
    def state(t,p):
        b=t+x+p*t*t
        m=((b*b+y*(1+p*t))/t).sqrt()/2
        r=b/(2*m)
        a=y.sqrt()/(2*m)
        K=(3*r**4+2*a*a*r*r+3*a**4)/(16*a**4*r**3*(r*r+a*a))-3*(r**4-a**4)*(a/r).atan()/(16*a**5*r**4)
        return m, -(1-p*a*a)**3*K
    m,h=state(t,s)
    _,hd=state(Series([1],prec=5),t*s)
    # Pure pressure curvature via the second pressure coefficient of the mass.
    pd,_=state(Series([1],prec=5),t*s)
    volume=s*(2*(t+x+s*t*t)*t+y)/(8*m)
    dp=-h[2]/volume[2]
    dt=(h[1]+volume[1]*dp)/m[1]
    ds=-(h[3]+volume[3]*dp)/(4*m[4])
    dv=(hd[1]+2*pd[2]*dp+volume[1]*ds)/(3*pd[1])
    return [v*x*x for v in (dp,dt,ds,dv,dp+dv-dt,dt-dp/2)]
for i in range(1,65):
    s=B(1)/6+B(hi-fmpq(1,6))*i/65
    x=root(s)
    for left,right in zip(metric(s,x),evaluate(s,x)[1]):
        assert left.overlaps(right) and max(left.rad(),right.rad())<B(2)**(65-bits)
points={}
for name,s,x in [('RN',B(1)/6,B(1)/6),('interior',B(195)/1000,None),('Kerr',ball(lo,hi),B(0))]:
    if x is None: x=root(s)
    v,sh=evaluate(s,x)
    points[name]=dict(s=rep(s),x=rep(x),R0=rep(v['R0']),b=rep(v['quartic']),shifts=list(map(rep,sh)))
    if name=='RN':
        for got,want in zip(sh,[B(14)/9,B(2)/3,-B(28)/9,-B(14)/9,-B(2)/3,-B(1)/9]):
            assert got.overlaps(want) and got.rad()<B(2)**(25-bits)
        assert v['R0'].overlaps(B(3)/8)
    if name=='Kerr':
        assert all(z==0 for z in sh)
        assert B('0.41380')<v['R0']<B('0.41381')
    print(name, v["R0"].str(24))
# Endpoints and step are exact rationals, last cell contains the exact Kerr root.
count=4096
start=fmpq(1,6)
step=(hi-start)/count
keys=list(v)+["dR0_cubed","minus_dx"]
rows=[]
mins=[10**20]*len(keys)
maxs=[0]*len(keys)
scale=10**8
for i in range(count):
    s=ball(start+i*step,start+(i+1)*step)
    vals,_=evaluate(s,root(s))
    # Derivative along the critical locus, distinct from fixed-charge partials.
    S=Series([s,1],prec=2)
    a=4*S*S*(4*S+3)
    b=4*S*(6*S*S+8*S+3)
    d=(1+2*S+2*S*S)*(8*S**3+10*S**2+2*S-1)
    X=-2*d/(b+(b*b+4*a*d).sqrt())
    Y=S*S-X*X
    M=((1+S+X)**2+(1+S)*Y).sqrt()/2
    P=(2*(1+S+X)+Y)/(8*M)
    T=(1+4*S+2*S*X+2*S*S)/(8*M)
    cubed=(3*S/(4*T))**3*(2*P)
    assert cubed[0].overlaps(vals['R0']**3)
    vals['dR0_cubed']=cubed[1]
    vals['minus_dx']=-X[1]
    row=[]
    for j,key in enumerate(keys):
        w=vals[key]*scale
        l=int(w.lower().floor().unique_fmpz())
        h=int(w.upper().ceil().unique_fmpz())
        assert l>0 and w>=l and w<=h
        row.append(l)
        mins[j]=min(mins[j],l)
        maxs[j]=max(maxs[j],h)
    rows.append(','.join(map(str,row)))
print(dict(zip(keys,mins)),dict(zip(keys,maxs)))
finish('curve'+str(bits),dict(bits=bits,N=N,boxes=count,closed_form_comparisons=64*6,start=str(start),step=str(step),
    kerr_bracket=[str(lo),str(hi)],points=points,shift_order='P,T,S_coordinate,v,R,TL',
    columns=keys,denominator=scale,lower=mins,upper=maxs,box_lower_csv=rows,
    normalization='first five margins divided by c*x^2, K per k, bare totals include x^2. Unit G log / geometric S. minus_dlogPhi is -dlogPhi/dlogS - 1. Final two columns are d(R0^3)/ds and -dx/ds.'))
