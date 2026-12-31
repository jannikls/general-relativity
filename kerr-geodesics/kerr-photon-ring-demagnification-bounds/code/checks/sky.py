"""Fresh floating-point solution for every sampled ray. No upstream root input."""
from mpmath import mp as m
import csv
m.dps=165
pi=m.pi
fresh={}
def ray(a,deg,j):
    if not a:
        return (3,m.sqrt(27),pi,m.exp(-pi),m.sqrt(27)*pi,pi)
    sn=m.sinpi(m.mpf(deg)/180)
    co=m.cospi(m.mpf(deg)/180)
    b=a*a
    def constants(r):
        P=2*r/(r-1)
        D=r*r-2*r+b
        L=(r*r+b-P*D)/a
        return L,P*P*D-(L-a)**2,P
    u=m.cospi(m.mpf(j)/180)
    def screen(r):
        L,H,P=constants(r)
        X=-L/sn
        # N=-Y*dY/dX by differentiating R=0 along R'=0
        N=X*co**2-sn*(a*P+L-a)
        return X,H+b*co**2-X*X*co**2,N
    def f(r):
        if not deg: return -constants(r)[0]
        X,Y2,N=screen(r)
        return N-u*m.sqrt(N*N+Y2)
    lo,hi=1+m.sqrt(1-b),m.mpf(4)
    for _ in range(26):
        t=(lo+hi)/2
        if f(t)>0: hi=t
        else: lo=t
    r=m.findroot(f,(lo,hi))
    L,H,P=constants(r)
    if not deg: L=m.mpf(0)
    if deg:
        X,Y2,N=screen(r)
        assert Y2>=-m.mpf('1e-146')
        h=X*u+m.sqrt(max(0,Y2))*m.sinpi(m.mpf(j)/180)
    else: h=m.sqrt(H+b)
    # Convert angular turning points to a positive Legendre parameter
    # using t -> pi/2-t. Second-kind contribution integrates cos^2(t).
    S=H+L**2-b
    Z=m.sqrt(S*S+4*b*H)
    T=(Z-S)/2
    z=T/Z
    K=m.ellipk(z)
    G=2*K/m.sqrt(Z)
    g=G*m.sqrt(6*r*r+b-H-L*L)
    dt=((r*r+b)*P+a*(L-a))*G+2*m.sqrt(Z)*(m.ellipe(z)-(1-z)*K)
    phi=a*(P-1)*G
    if not deg: phi+=pi
    else:
        n=T/b
        phi+=2*L*m.ellippi(n/(n-1),z)/((1-n)*m.sqrt(Z))+2*pi*(L<0)
    return r,h,g,m.exp(-g),dt,phi
names='r h gamma exp tau delta'.split()
for spin in [0,2500,5000,7500,9000,9900,9999]:
    for i in ([0,17,30,50,70,90] if spin else [0]):
        base=f'sky/{spin}/{i}/'
        p={}
        for j in range(0,181,5):
            p[j]=dict(zip(names,ray(m.mpf(spin)/10000,i,j)))
        for j in p:
            p[j]['d']=p[j]['h']+p[180-j]['h']
            for name,val in p[j].items(): fresh[base+str(j)+'/'+name]=val
        x,y,middle=(p[j]['d'] for j in [0,90,45])
        fresh[base+'vertical']=y
        fresh[base+'horizontal']=x
        fresh[base+'asym']=1-x/y
        if i:
            c=(x*x+y*y-2*middle**2)/(2*(x+y-2*middle))
            if c>=x: c=x-(y-x)/1000
            fresh[base+'fitC']=c
            fresh[base+'fitX']=x-c
            fresh[base+'fitY']=y-c
        else: fresh[base+'resLo']=fresh[base+'resHi']=0
    print('solved spin',spin)
d={k:(m.mpf(l),m.mpf(h)) for k,l,h in list(csv.reader(open('../data/bounds.tsv'),delimiter='\t'))[1:] if k.startswith('sky/')}
for k,v in fresh.items():
    l,h=d[k]
    assert l<=v<=h,(k,m.nstr(v-l,12),m.nstr(v-h,12))
missing=d.keys()-fresh.keys()
assert len(missing)==90 and all(k.endswith(('/resLo','/resHi','/cells')) for k in missing)
print(len(fresh),'of',len(d),'sky keys independently solved inside intervals, excluding 90 adaptive diagnostics')
rows=list(csv.DictReader(open('../data/sky.tsv'),delimiter='\t'))
assert len(rows)==1369
for row in rows:
    key='sky/'+str(round(float(row['spin'])*10000))+'/'+row['inclination_deg']+'/'+row['normal_deg']+'/'
    for name in names+['d']:
        # Rounded display check, allow a final unit due to binary64 conversion
        v=fresh[key+name]
        assert abs(v-m.mpf(row[name]))<=m.power(10,m.floor(m.log10(abs(v)))-12)
print('1369 x 7 display checks to one final place')
print('PASS')
