"""Independent calculation. Only physical inputs, evaluation locations, and comparisons use the archive.
We compute the differential operator on monomials, avoiding target recurrence constants.
Finite-depth convergence checks are numerical, not interval certificates."""
from flint import acb as C, arb as R, ctx
import csv,math
ctx.prec=220
J=C(0,1)
def rows(n):return list(csv.DictReader(open(n+'.csv')))
systems={r['id']:r for r in rows('data/cases')}
def angular(m,e,jmax):
    # S=(1-x*x)^(m/2) sum b_j x^j. Minimal Taylor solution at x=0.
    # (j+1)(j+2)b_{j+2} = [(j+m)(j+m+1)-lambda] b_j + e b_{j-2}
    value=C(m*(m+1))
    for k in range(50):
        ratio=C(0)
        for j in range(jmax,0,-2):
            ratio=-e/((j+m)*(j+m+1)-value-(j+1)*(j+2)*ratio)
        new=(m*(m+1)-2*ratio).mid()
        if abs(new-value)<R("1e-49"):return new
        value=new
    raise ArithmeticError('angular')
def mismatch(w,u,a,m,depth,order):
    slope=(1-a*a).sqrt()*2
    rp=1+slope/2
    fall=(u*u-w*w).sqrt()
    exponent=(2*w*w-u*u)/fall-1
    ingoing=-J*((rp*rp+a*a)*w-a*m)/slope
    separation=angular(m,a*a*(u*u-w*w),order)
    # D[f z^n]/(f z^n), D is the separated radial ODE, f the endpoint prefactor.
    # Subtract the simple pole at z=0. What remains must be affine in z.
    def act(n,z):
        z=R(z); h=1-z
        r=rp+slope*z/h
        logd=n+ingoing+exponent*z/h-fall*slope*z/h**2
        diff=exponent/h**2-fall*slope*(1+z)/h**3
        potential=((r*r+a*a)*w-a*m)**2/(r*r-2*r+a*a)-u*u*r*r-separation-a*a*w*w+2*a*m*w
        return h*h*(logd**2/z+diff)+potential-n*(n+2*ingoing)/z
    vals=[]
    for n in (0,1):
        a1,a2=act(n,'0.25'),act(n,'0.75')
        constant=(3*a1-a2)/2; linear=2*(a2-a1)
        assert abs(act(n,'0.5')-constant-linear/2)<R('1e-45')
        vals.append((constant,linear))
    # Coefficient in row n uses powers n+1, n and n-1. Known n^2 term is from d^2/dz^2.
    b,c=vals[0]; beta=vals[1][0]-b+2; gamma=vals[1][1]-c-1
    r=C(0)
    for n in range(depth,0,-1):
        num=c+(n-1)*(gamma+n-1)
        den=b+n*(beta-2*n)+(n+1)*(n+1+2*ingoing)*r
        r=(-num/den).mid()
    return (b+(1+2*ingoing)*r).mid()
def root(u,a,m,depth,order,start=None):
    if start is None:start=u*(1-u*u/(2*(m+1)**2))
    x=C(start).mid();y=x+C('1e-9','1e-12')
    f=lambda w:mismatch(w,u,a,m,depth,order)
    fx=f(x)
    for j in range(25):
        fy=f(y)
        if abs(fy)<R('1e-39'):return y
        x,y,fx=y,(y-fy*(y-x)/(fy-fx)).mid(),fy
    raise ArithmeticError(('secant',u,a,m,y,fy))
def constants(i,m):
    r=systems[i]
    mass,a,age,da=(R(r[k]) for k in ('M','a','years','delta'))
    g=mass*R('4.925490947e-6')
    L=(mass**2*R('8.35e75')*da/m).log()
    return a,g,L,g*L/(age*36525*864*2)
def out(x):return x.mid().str(17,radius=False)
hbar=R('6.582119569e-16')
print('Dimensionless eigenfrequencies, solver precision',ctx.prec)
print('constants from nominal GM_sun and exact SI',out(R('1.3271244e20')/299792458**3),out(R('6.62607015e-34')/(2*R.pi()*R('1.602176634e-19'))))
print('squared solar mass in Planck units',out(R('1.3271244e20')**2/(R('6.67430e-11')*299792458*R('6.62607015e-34')/(2*R.pi()))))
for v in rows('results/certified_intervals'):
    name=v['id'];m=int(v['m'])
    if not (name=='M33' or (name,m) in [('Ark',2),('NGC',3),('DDlo',1),('DDhi',1),('Cyg',1)]):continue
    a,g,L,limit=constants(name,m)
    lower,upper=map(R,[v['alpha_lo'],v['alpha_hi']])
    mid=(lower+upper)/2
    targets=[lower,mid,upper]
    if m==2:
        energies=('4.46245e-12','4.49694e-12') if name=='M33' else ('3.53773e-17','3.56120e-17')
        targets+=[g*R(val)/hbar for val in energies]
    ref=next(r for r in rows('results/witnesses') if r['id']==name and int(r['m'])==m and r['label']=='peak')
    for u in targets:
        assert lower-R('1e-45')<u<upper+R('1e-45')
        n=10000 if name=='Cyg' else 5000
        # For higher modes use only a rounded real frequency as the starting location.
        # Cubic binding energy transport from the center. No imaginary seed from the table.
        guess=None if m==1 else u-(mid-R(format(float(ref['Re']),'.7f')))*(u/mid)**3
        z=root(u,a,m,n,36,guess)
        w=root(u,a,m,n*2,64,z)
        assert abs(z-w)<R('1e-23'),(z,w)
        assert w.real<u and w.real<m*a/(2+2*(1-a*a).sqrt())
        assert w.imag>R(v['wi_floor'])>limit,(name,m,w)
        print(name,m,'u',out(u),'eV',out(u*hbar/g),'Re Im',out(w.real),out(w.imag),'depth_delta',float(abs(z-w)),'need',out(limit),'tau_years',out(g*L/(2*w.imag*31557600)))
        if u is mid:
            assert abs(u-R(ref['alpha']))<R('1e-40')
            offset=abs(w-C(R(ref['Re']),R(ref['Im'])))
            print('center distance',out(offset),'radius',ref['radius'])
            assert offset<R(ref['radius'])
pairs=[]
for i in ('DDlo','DDhi'):
    a,g,L,lim=constants(i,1)
    # Solve Im omega - required = 0 from two independent brackets, no archived guesses.
    def edge(u0,u1):
        def fn(x):
            z=root(x,a,1,10000,42)
            return (z.imag-lim).mid()
        x,y=R(u0),R(u1)
        fx=fn(x)
        for j in range(18):
            fy=fn(y)
            if j==0:assert fx*fy<0
            if abs(fy)<R('1e-27'):break
            x,y,fx=y,(y-fy*(y-x)/(fy-fx)).mid(),fy
        assert abs(root(y,a,1,20000,64).imag-lim)<R('1e-26')
        return hbar*y/g
    pair=[hbar/g*(48*lim/a).root(9),hbar/g*a/(2+2*(1-a*a).sqrt()),edge('.13','.16'),edge('.249','.254')]
    print(i,'leading then CF',*[out(x) for x in pair]);pairs.append(pair)
lo,hi,cflo,cfhi=[op(float(x),float(y)) for op,x,y in zip((max,min,max,min),*pairs)]
print('matched percent',100*(cflo/lo-1),100*(cfhi/hi-1))
assert round(100*(cflo/lo-1),2)==16.18
print('PASS independent radial ODE / angular Taylor CF')
