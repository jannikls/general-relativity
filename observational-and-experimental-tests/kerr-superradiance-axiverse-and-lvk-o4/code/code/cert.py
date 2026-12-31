"""Infinite-tail, complex Rouché certificates. Run from a directory with the selected input CSV and cases.csv."""
from kg_kerr_arb import *
import sys,csv,math,os,platform,time,json,traceback,resource
from concurrent.futures import ProcessPoolExecutor
def unit(c,N):
    # For every n>=N prove |beta_n|>|alpha_n|+|gamma_n| by squaring twice.
    A,B,U,V,E,F,s=c
    def sq(a,b,d):
        a,b,d=map(C,(a,b,d))
        P=flint.arb_poly([a.real,b.real,d.real])
        Q=flint.arb_poly([a.imag,b.imag,d.imag])
        return P*P+Q*Q
    al=sq(1,A,B); ga=sq(1,E,F)
    D=sq(2,U,-V)-al-ga
    L=D*D-4*al*ga
    assert L[0]==0
    x=R(0).union(R(1)/N)
    return D(x)>0 and flint.arb_poly(L.coeffs()[1:])(x)>0
def disk(w,a,u,m,N,k=None):
    c=coeff(w,a,u,m,False,k)
    A,B,U,V,E,F,s=c
    assert unit(c,N)
    T=C(0);r=R(1);small=R("1e-5")
    # Exact disk image under gamma/(D-alpha*t), plus rounding and parameter uncertainties.
    for n in range(N-1,0,-1):
        j=n*n
        al=j+n*A+B
        D=2*j+n*U-V-al*T
        G=j+n*E+F
        q=al.abs_upper()*r
        if n>=N-6 or r>small:
            h=D.real*D.real+D.imag*D.imag-(abs(al)*r)**2
            assert h>0,(n,'pole',h)
            T=G*D.conjugate()/h
            r=(G.abs_upper()*q/h+T.rad()).upper()
        else:
            gap=D.abs_lower()-q
            assert gap>0,(n,'pole',gap)
            T=G/D
            r=(T.abs_upper()*q/gap+T.rad()).upper()
        T=T.mid()
    return V+B*box(T,r)
def number(z,n=30):return z.mid().str(n,radius=False)
def proof(row,d,bits,verbose=False):
    ctx.prec=bits
    a,M,t,delta=map(R,(d['a'],d['M'],d['years'],d['delta']))
    m=int(row['m']);u=R(row['alpha'])
    need=(R('8.35e75')*M*M*delta/m).log()*R('4.925490947e-6')*M/(2*31557600*t)
    nu=C(R(row['nuR']),R(row['nuI']))
    k=2*u*u/(nu+(nu*nu+8*u*u).sqrt())
    z=(u*u-k*k).sqrt().mid()
    s=coeff(z,a,u,m,False)[-1]
    N=max(650,math.ceil(280/float(s.real)**2))
    while not unit(coeff(z,a,u,m,False),N):N=N*3//2
    rho=min(R('1e-7'),(u-z.real)/2000).mid()
    def f(w,y=u):return disk(w,a,y,m,N)
    for it in range(10):
        try:
            bound=f(box(z,rho),box(u,rho)).abs_upper()
            if bound.is_finite(): break
        except AssertionError: pass
        rho=(rho/10).mid()
    else: raise ArithmeticError('Cauchy box')
    base=z;outer=rho
    h=(rho*R('1e-10')).mid()
    F=f(z); L=((f(z+h)-F)/h)
    slope=L.mid()
    err=L.rad()+2*bound*h/rho**2
    assert h>0 and h<rho/2 and abs(slope)>0
    mid=(z-F.mid()/slope).mid()
    for attempt in range(3):
        dist=(mid-z).abs_upper()
        # radius chosen for simultaneous enclosure in alpha
        r=(max(R('1e-24'),min(R('1e-14'),max(abs(mid.imag),need)*R('1e-5')))).mid()
        D=dist+r
        eps=(r*abs(slope)*rho/(32*bound)).mid()
        assert 0<eps<rho/2 and D<rho/2
        residual=(F+slope*(mid-z)).abs_upper()
        ratio=(residual+err*D+2*bound*(D/rho)**2+4*bound*eps/rho)/(abs(slope)*r)
        if verbose:print('proof',N,bound,rho,mid,r,ratio,flush=True)
        if ratio<R('0.9'):break
        z=mid
        rho=(outer/2).mid()
        assert abs(z-base)+rho<outer and h<rho/2
        F=f(z);L=(f(z+h)-F)/h
        slope=L.mid();err=L.rad()+2*bound*h/rho**2
        mid=(z-F.mid()/slope).mid()

    else: raise ArithmeticError(('Rouche',ratio))
    # Verify disk bounds after outward-safe serialization.
    cr,ci=number(mid.real,45),number(mid.imag,45)
    rad=number(r*R('1.01'),9); du=number(eps*R('0.99'),9)
    assert 0<R(du)<eps and r+abs(mid-C(R(cr),R(ci)))<R(rad)
    w=box(C(R(cr),R(ci)),R(rad));y=u+R(0,R(du))
    assert 0<w.real<y and y>0 and 0<a<1
    oh=horizon(a,m)
    if w.imag>need and w.real<oh: decision='fast'
    elif w.imag<need: decision='slow'
    else: raise ArithmeticError(('undecided',w,need))
    return dict(id=d['id'],m=m,label=row['label'],alpha=row['alpha'],bits=bits,N=N,Re=cr,Im=ci,radius=rad,alpha_radius=du,ratio_bound=number(ratio.upper()+R('1e-10'),12),decision=decision)
def job(args):
    row,d,bits=args
    start=time.monotonic()
    try:out=proof(row,d,bits)
    except Exception as e:
        out=dict(row,bits=bits,fail=traceback.format_exc())
    out.update(seconds=round(time.monotonic()-start,3),maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return out
if __name__=='__main__':
    cases={r['id']:r for r in csv.DictReader(open('cases.csv'))}
    tasks=[(r,cases[r['id']],b) for r in csv.DictReader(open(sys.argv[1])) for b in (256,512)]
    print(json.dumps(dict(host="replay",machine=platform.machine(),flint=flint.__version__,python=platform.python_version(),workers=int(sys.argv[2]))),flush=True)
    from concurrent.futures import as_completed
    with ProcessPoolExecutor(int(sys.argv[2])) as pool:
        for fut in as_completed([pool.submit(job,x) for x in tasks]):
            print(json.dumps(fut.result()),flush=True)
