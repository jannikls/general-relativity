"""Cross-checks only, using mpmath at 58 decimal digits."""
from mpmath import mp as m
from pathlib import Path
import csv
m.dps=58
d={row['quantity']:tuple(m.mpf(row[key]) for key in ('lower','upper')) for row in csv.DictReader(open('data/bounds.tsv'),delimiter='\t')}
def mid(k):return sum(d[k])/2
def close(k,v,eps='1e-39'):
    assert abs(mid(k)-v)<m.mpf(eps),(k,v,mid(k))
def inside(k,v):
    assert d[k][0]<v<d[k][1],(k,v,d[k])
# Reconstruct the benchmark independently using theta as integration variable.
rk=m.mpf(27)/10
a2=m.mpf(2187)/3700
P=(rk**2+a2)/(rk**2-2*rk+a2)
bc=m.sqrt((rk**2+a2)*P)
def angular(t):
    return m.sqrt(bc**2-a2*m.sin(t)**2)
G=m.quad(lambda t:1/angular(t),[0,m.pi])
close('twin/KerrDelta',m.pi+m.sqrt(a2)*(P-1)*G)
close('twin/KerrTau',m.quad(angular,[0,m.pi]))
close('twin/staticDelta',m.pi)
close('twin/staticTau',m.pi*bc)
close('model/Kerr/g',G*m.sqrt(6*rk**2+2*a2-bc**2))
print('Polar angular quadratures checked')
count=0
for k in d:
    if not (k.startswith('sky/') and k.endswith('/r')):continue
    _,a,i,t,_=k.split('/')
    a=m.mpf(a)/10000;i=m.radians(int(i));t=m.radians(int(t));r=mid(k);prefix=k[:-1]
    if not a:continue
    L=(r*r*(3-r)-a*a*(r+1))/(a*(r-1))
    eta=r**3*(4*a*a-r*(3-r)**2)/(a*a*(r-1)**2)
    if i:
        X=-L/m.sin(i);Y2=eta+a*a*m.cos(i)**2-X*X*m.cos(i)**2
        close(prefix+'h',X*m.cos(t)+m.sqrt(max(0,Y2))*m.sin(t))
    else:close(prefix+'h',m.sqrt(eta+a*a))
    R=lambda x:(x*x+a*a-a*L)**2-(x*x-2*x+a*a)*(eta+(L-a)**2)
    assert abs(R(r))+abs(m.diff(R,r))<m.mpf('1e-45')
    chi=m.sqrt(m.diff(R,r,2)/2)
    u0=(1-(eta+L*L)/(a*a))/2
    z=m.sqrt(u0*u0+eta/a**2)
    p=u0+z;w=z-u0
    if abs(p)<m.mpf('1e-48'):p=m.mpf(0)
    # Symmetric Carlson forms on the Mino polar integral.
    G=2*m.elliprf(0,w+p,w)/a
    It=2*p*w*m.elliprd(0,w+p,w)/(3*a)
    P=(r*r+a*a-a*L)/(r*r-2*r+a*a)
    T=((r*r+a*a)*P+a*(L-a))*G+a*a*It
    phi=a*(P-1)*G
    if i:phi+=L*(G+2*p*m.elliprj(0,1+p/w,1,1-p)/(3*a*m.sqrt(w)))+2*m.pi*(L<0)
    else:phi+=m.pi
    close(prefix+'gamma',chi*G)
    close(prefix+'tau',T)
    close(prefix+'delta',phi,'1e-34')
    count+=1
print(count,'rotating images checked in Bardeen coordinates and Carlson forms')
names=['Schw','Kerr','RN','Hayward','Bardeen','IE','Twin']
for name in names:
    p=mid('twin/l' if name=='Twin' else 'model/'+name+'/param')
    r=mid('twin/r' if name=='Twin' else 'model/'+name+'/r')
    h=mid('twin/h') if name=='Twin' else 2-3*p
    def A(x):
        if name=='RN':return 1-2/x+p/x**2
        if name=='Hayward':return 1-2*x**2/(x**3+2*p)
        if name=='Bardeen':return 1-2*x**2/(x**2+p)**m.mpf('1.5')
        if name in ['IE','Twin']:
            N=(x-p)**3*(x-h)
            return N/(N+2*x**3-p*x*x)
        return 1-2/x
    s=p if name=='Kerr' else 0
    if name!='Kerr':
        base='model/'+('Kerr' if name=='Twin' else name)+'/'
        close(base+'D',r**2/27/A(r));close(base+'U',A(r)-r*r*m.diff(A,r,2)/2)
        assert abs(m.diff(lambda x:A(x)/x**2,r))<m.mpf('1e-43')
    for j in range(12 if name=="Twin" else 8):
        src=m.mpf([216,240,245,260][j%4])/100
        k='finite/'+name+'/b'+str(j)
        n=1+j//4
        if j>=8:
            side,n=(j-8)//2,1+j%2
            src=m.mpf([2376,2648][side])/1000
            k='witness/'+str(side)+'/beta'+str(n)
        def travel(b):
            # Real radial coordinate, with a split at the potential maximum.
            return m.quad(lambda x:b/m.sqrt((x*x+s)**2-(x*x*A(x)+s)*b*b),
                           [src,r,4,m.inf])-(2*n+1)*m.ellipk(s/b**2)
        assert travel(d[k][0])<0<travel(d[k][1]),k
    print(name,'radial endpoints checked')
print('PASS')
