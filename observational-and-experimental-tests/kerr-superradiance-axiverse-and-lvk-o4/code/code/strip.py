"""Uniform growth on resolved mass intervals, via interpolation of analytic residuals."""
from cert import *
def band(row,d,bits,verbose=False):
    ctx.prec=bits
    a,M,t,delta=map(R,(d['a'],d['M'],d['years'],d['delta']))
    m=int(row['m']);u=R(row['alpha'])
    need=(R('8.35e75')*M*M*delta/m).log()*R('4.925490947e-6')*M/(2*31557600*t)
    nu=C(R(row['nuR']),R(row['nuI']))
    k=2*u*u/(nu+(nu*nu+8*u*u).sqrt())
    z=(u*u-k*k).sqrt().mid()
    s=coeff(z,a,u,m,False)[-1]
    N=max(520,math.ceil(215/float(s.real)**2))
    while not unit(coeff(z,a,u,m,False),N):N=N*3//2
    def ff(w,y):
        A,B,U,V,E,F,S=[i.mid() for i in coeff(w,a,y,m,False)]
        n0=N//2
        T=(1-S*R(n0).rsqrt()).mid()
        for n in range(n0-1,0,-1):
            j=n*n;T=((j+n*E+F)/(2*j+n*U-V-(j+n*A+B)*T)).mid()
        return (V+B*T).mid()
    def solve(y):
        q=(z+(y-u)*(1-3*(u-z)/u)).mid()
        h=R('1e-14')
        for _ in range(3):
            v=ff(q,y);q=(q-v*h/(ff(q+h,y)-v)).mid()
        return (y-q).mid()
    def evaluate(D,t):
        out=C(0)
        for c in reversed(D):out=c+out*t
        return out
    # Polynomial in t representing alpha - w. No accuracy assumption on its fit.
    for j in range(10):
        width=R('0.00002')/2**j
        if not j:
            D=[C(0)]*5
            ts=[R(i)/2 for i in range(-2,3)]
            for ti in ts:
                p=flint.arb_poly([1])
                for tj in ts:
                    if ti!=tj:p=p*flint.arb_poly([-tj,1])*(1/(ti-tj))
                v=solve(u+width*ti)
                D=[c+v*p[l] for l,c in enumerate(D)]
            D=[c.mid() for c in D]
        else:
            D=[c/(2**l) for l,c in enumerate(D)]
        R0=R(7);X=(width*(u-z.real)/u*8).mid()
        T=box(C(0),R0);Y=u+width*T
        H=evaluate(D,T)+box(C(0),X)
        try:
            K=(H*(2*Y-H)).sqrt()
            assert K.real>0
            B=disk(Y-H,a,Y,m,N,K).abs_upper()
            if B.is_finite(): break
        except AssertionError: pass
    else: raise ArithmeticError('strip bound')
    n=20
    h=(X*R('1e-11')).mid()
    fs=[];gs=[]
    for i in range(n):
        node=(R.pi()*(2*i+1)/(2*n)).cos()
        y=u+width*node
        w=y-evaluate(D,node)
        v=disk(w,a,y,m,N)
        fs.append(v)
        gs.append((disk(w+h,a,y,m,N)-v)/h)
    # Sup norm via the Chebyshev coefficients. Interpolation remainder by contour.
    def coefs(v):
        return [sum(c*((R.pi()*(2*i+1)*l)/(2*n)).cos() for i,c in enumerate(v))*(2 if l else 1)/n for l in range(n)]
    rem=B*R0/(R0-1)*2**(1)/(2*(R0-1))**n
    res=sum(abs(c) for c in coefs(fs))+rem
    der=coefs(gs);L=der[0].mid()
    err=der[0].rad()+sum(abs(c) for c in der[1:])+rem/X+4*n*B*h/X**2
    assert 0<h<X/2
    r=min(X/4,(abs(L)*X**2/(16*B)),(z.imag-need)/4).mid()
    ratio=(res+err*r+2*B*(r/X)**2)/(abs(L)*r)
    Z=u+width*R(0,1)-evaluate(D,R(0,1))
    w=box(Z,r)
    if verbose:print('proof',row['id'],m,float(width),*[float(x) for x in (X,B,res,err,abs(L),r,ratio)],flush=True)
    assert 0<r<X/2 and ratio<R('0.95'),(ratio,res,err,r)
    assert w.imag>need and w.real<horizon(a,m) and w.real>0 and w.real<u-width
    assert u>width
    floor=number(w.imag.lower()*R('0.99999'),10)
    assert need<R(floor)<w.imag
    return dict(id=d['id'],m=m,alpha=row['alpha'],width_divisor=2**j,wi_floor=floor,ratio_bound=number(ratio.upper()+R('1e-9'),10),bits=bits,N=N)
def work(args):
    r,d,b=args
    try:return band(r,d,b)
    except Exception:return dict(id=d['id'],m=r['m'],bits=b,fail=traceback.format_exc())
if __name__=='__main__':
    cases={r['id']:r for r in csv.DictReader(open('cases.csv'))}
    tasks=[(r,cases[r['id']],b) for r in csv.DictReader(open(sys.argv[1] if len(sys.argv)>1 else 'first.csv')) for b in (256,512) if r['label']=='peak' and ((r['id'] in ['DDlo','DDhi'] and r['m']=='1') or (r['id'] in ['M33','NGC','Ark','LMC','CygAlt','GRS','Cyg','CygShort','M33low','Sgr','MAXI'] and (r['id'],r['m'])!=('Sgr','4') and (r['id']!='MAXI' or len(sys.argv)>1 and sys.argv[1]=='tiles.csv')))]
    print(json.dumps(dict(host="replay",machine=platform.machine(),flint=flint.__version__,python=platform.python_version())),flush=True)
    with ProcessPoolExecutor(4) as pool:
        for record in pool.map(work,tasks):print(json.dumps(record),flush=True)
