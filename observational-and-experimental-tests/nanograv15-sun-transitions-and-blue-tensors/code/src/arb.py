"""Independent 192-bit interval checks on the archived decimal tables and binary64 KDE.
No imports of model.py, no use of floating point to decide a physical inequality.
"""
if not __debug__: raise SystemExit('Assertions required. Run without -O or PYTHONOPTIMIZE.')
from pathlib import Path
import numpy as np
from flint import arb as A,ctx
import hashlib,io,zipfile,sys,json,resource
ctx.prec=192
pi=A.pi()
D=Path('data/raw')
cert={'bits':ctx.prec,'inputs':{}}
def save(key,x):
    assert x.is_finite()
    cert[key]=x.str(22)
def data(name):
    p=D/name
    cert['inputs'][name]=hashlib.sha256(p.read_bytes()).hexdigest()
    return p
def table(name,ix):
    return [tuple(A(line.split()[j]) for j in ix) for line in data(name).read_text().splitlines()
            if line.strip() and not line.startswith('#')]
with zipfile.ZipFile(data('ceffyl_data.zip')) as z:
    def arr(key):
        p,=[p for p in z.namelist() if '{hd}' in p and p.endswith('/'+key+'.npy')]
        return np.load(io.BytesIO(z.read(p)),allow_pickle=False)
    F=list(map(lambda x:A(float(x)),arr('freqs')))
    d=arr('density')[0]
    assert d.shape==(30,10000) and np.isfinite(d).all()
    assert all(abs(A(float(x))-(-9+A(5)*j/9999))<A('1e-12') for j,x in enumerate(arr('log10rhogrid')))
g=table('standardmodel2018.dat',(0,1,3))
tr=table('transferfunction.dat',(1,2))
for tab in (g,tr):
    assert all(a[0]<b[0] for a,b in zip(tab,tab[1:]))
for name in ['O3','O4a']:
    ul=table('UL_array_'+name+'_final.txt',(0,1))
    assert all(v>0 for _,v in ul)
    assert all(a[0]<b[0] for a,b in zip(ul,ul[1:]))
    save(name+'_flat_h2',next(v for a,v in ul if a.is_zero())*A('.679')**2)
H=A(100000)/A('3.0856775814913673e22')
pivot=A('.05')*299792458/(2*pi*A('3.0856775814913673e22'))
C=[8*pi**4*f**5/(H**2*F[0]) for f in F]
def transfer(f):
    if f<tr[0][0]: return tr[0][1]
    for (a,y),(b,z) in zip(tr,tr[1:]):
        if f<b:
            assert f>a
            return y*(z/y)**((f/a).log()/(b/a).log())
    raise ValueError
K=list(map(transfer,F[:14]))
save('f2',F[1]); save('transfer2',K[1]); save('pivotHz',pivot)
assert K[1]<A('1.1e-6')
# f^.85 K(f) increasing on every log-linear segment, including the flat extension.
for (a,y),(b,z) in zip(tr,tr[1:]):
    assert (b/a)**A('.85')*z>y
ratio=(F[7]/F[0])**A('1.15')*K[7]/K[0]
edge_ceiling=K[7]*A('-5.75').exp()
assert ratio<A('7.5') and edge_ceiling<A('3e-9')
save('md_ratio_ceiling',ratio);save('md_y8_per_Pedge_ceiling',edge_ceiling)
assert all(v>A('6.7e-7') and v>K[1]/2 for _,v in tr)
assert 25/A(5).exp()>F[1]
low=(F[1]/pivot)**A('.75')
growth=(25/F[1])**A('.75')
assert 1<low<620000 and growth>20000000 and growth*(-A(10)).exp()>900
save('low_tilt_G',low);save('upper_tilt_growth_floor',growth)
save('growth_after_max_MD_loss',growth*(-A(10)).exp())
limit=A('2.8e-9')*A('.679')**2
assert limit<A('1.3e-9')
save('O4_flat_h2',limit)
assert A('.036')*620000*A('2.1e-9')*A('1.1e-6')<A('1e-10')
assert A('1e-10')*900/2>limit
# Enclose the redshift on each table cell, allowing any interpolation between endpoints.
assert g[0][0]<A('.005') and g[-1][0]>10
for (a,r,s),(b,u,v) in zip(g,g[1:]):
    if b<A('.005') or a>10: continue
    assert min(r,u)>10 and max(s,v)<100
    assert max(r,u)/100*(100/min(s,v))**(A(4)/3)<A('2.2')
params={3:('1.175','.0200'),4:('3.8272','.09968'),5:('7.1875','.25825'),
        8:('21.4784','.99456'),10:('33.47','1.619')}
for N in (3,4,5,6,7,8,9,10,30):
    l,s=map(A,params[N]) if N in params else (A('.360')*N*N-A('1.88'),A('.0182')*N*N-A('.194'))
    target=16*pi*s**3/(3*l*l*160)
    a,b=A('.932'),A(1)
    assert 0<target<a*(1-a)**2 and a>A(2)/3
    for _ in range(120):
        m=(a+b)/2
        if m*(1-m)**2>target: a=m
        else:
            assert m*(1-m)**2<target
            b=m
    t=a.union(b)
    beta=160*(3*t-1)/(1-t)
    ad=30*l/(8*pi**2*(N*N-1)*t**4)
    assert beta>4000 and ad<A('.19') and A('2.2')*(2+ad)<6
    assert ad/2<A('.1') and A('1.67e-5')*A('.11')/A('1.42')<A('1.3e-6')
    save('t_'+str(N),t);save('beta_'+str(N),beta);save('alphaD_'+str(N),ad)
# Shape upper bounds obtained by dropping positive terms in the denominators.
shift=A('.005')/100*A('.1').sqrt()*4000
fs=A('1.9e-5')*shift
fe=A('1.65e-5')*A('.62')/A('2.7')*shift
for i,f in enumerate(F):
    ymax=A('2.65e-6')*6/100/4000*(f/fs)**3*(A(7)/4)**A('3.5') + \
          A('1.3e-6')*6/100/4000**2*A('3.8')*(f/fe)**A('2.8')
    assert ymax<C[i]*A('1e-18')
    save('thin_floor_ratio_'+str(i+1),ymax/(C[i]*A('1e-18')))
# Hard and MD witnesses. Integrate exactly on each power-law segment.
def witness(key,r,n,T,md):
    r,n,T=A(r),A(n),A(T)
    for (a,ga,sa),(b,gb,sb) in zip(g,g[1:]):
        if a<T<b:
            gr=ga+(gb-ga)*(T-a)/(b-a)
            gs=sa+(sb-sa)*(T-a)/(b-a)
            break
    fr=(pi**2*gr/90).sqrt()*T*A('2.34865e-13')/A('2.435e18')*(A('3.931')/gs)**(A(1)/3)/(2*pi*A('6.582119569e-25'))
    edge=fr*(A(5).exp() if md else 1)
    assert 0<r<A('.036') and F[1]<fr and edge<25
    def P(f): return r*A('2.1e-9')*(f/pivot)**n
    knots=[(A('1e-12'),tr[0][1])]+[(a,y) for a,y in tr if a<fr]+[(fr,transfer(fr))]
    total=A(0)
    for (a,y),(b,z) in zip(knots,knots[1:]):
        p,q=P(a)*y,P(b)*z
        assert b>a and (p<q or q<p)
        total+=(q-p)*(b/a).log()/(q/p).log()
    if md: total+=P(fr)*transfer(fr)*(5*(n-2)).expm1()/(n-2)
    assert 0<total<A('5.6e-6')*A('.226')
    assert (P(edge)>1 if key=='mdBlue' else P(edge)<1)
    save(key+'_fr',fr);save(key+'_edge',edge);save(key+'_DeltaN',total/A('5.6e-6'))
    save(key+'_Pmax',P(edge))
    out=[]
    for i,f in enumerate(F[:14]):
        if f<fr: y=P(f)*K[i]
        else:
            assert fr<f<edge
            y=P(f)*transfer(fr)*(fr/f)**2
        save(key+'_y'+str(i+1),y)
        out.append(y)
    assert out[1]>A('1e-10')
    return out
examples={'hard':witness('hard','1.35e-12','2.25','1.2',False),
          'md':witness('md','.0011','1.10','.7',True),
          'mdBlue':witness('mdBlue','3.3e-12','2.2','.65',True)}
# Rigorous CDF enclosures for the continuous exp(linear log-KDE) at specified powers.
# Rectangles bypass any normalization convention. A partial cell is included only in the upper sum.
for i,row in enumerate(d[:14]):
    e=[A(float(v)).exp() for v in row]
    low=[A(0)];high=[A(0)]
    for j in range(len(e)-1):
        a,b=(j,j+1) if row[j]<=row[j+1] else (j+1,j)
        low.append(low[-1]+e[a]);high.append(high[-1]+e[b])
    def cdf(y):
        u=((y/C[i]).log()/A(10).log()/2+9)*9999/5
        j=int(float(u))
        assert 0<=j<9999 and j<u<j+1
        return low[j]/high[-1],high[j+1]/low[-1]
    if i==0:
        q,_=cdf(A('4.6e-10'))
        assert q>A('.975'),q
        save('cdf1_at_4.6e-10_lower',q)
    if i==7:
        _,q=cdf(A('3.5e-9'))
        assert q<A('.025'),q
        save('cdf8_at_3.5e-9_upper',q)
    if i==1:
        _,mass=cdf(A('1e-10'))
        assert mass<A('.001')
        save('f2_mass_below_target_upper',mass)
    for key,spectrum in examples.items():
        a,b=cdf(spectrum[i])
        if key!='md' or i<3: assert a>A('.025') and b<A('.975'),(key,i,a,b)
        save(key+'_cdf_lo'+str(i+1),a);save(key+'_cdf_hi'+str(i+1),b)
p=Path('out')/('arb_'+sys.argv[1]+'.json')
p.write_text(json.dumps(cert,sort_keys=True,indent=2)+'\n')
print('PASS',len(cert),'fields',hashlib.sha256(p.read_bytes()).hexdigest(),'maxrss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
