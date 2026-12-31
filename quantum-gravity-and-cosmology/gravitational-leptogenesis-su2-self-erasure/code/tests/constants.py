"""Independent calculation. Direct high order K functions, distinct mesh, interval extrema and finite tails."""
from flint import arb as A,acb,ctx
from pathlib import Path
import re
ctx.prec=224
ctx.threads=1
def ball(s):
    return A(s.strip('[]').replace('+/-','0 +/-',1) if s.startswith('[+/-') else s.strip('[]'))
def published(name):
    return Path('results/arm64/'+name+'-512.txt').read_text()
def pretty(x):
    return x.str(18)
P=A.pi()
g=A(427)/4
H=P*2435323*10**12*(A(21)*36/(2*10**13)).sqrt()
te=(A(90)/g).sqrt().sqrt()*(H*2435323*10**12/P).sqrt()
ts=A(1317)/10
r=ts/te
kap=7/(2528*P**2)
C=kap*45*(H/te)**3/(2*P**2*g)
Cs=C*r**3
Cd=C*(16*10**12/te)**3
obs=A(87)/10**12
def orders(v):return (obs/v).log()/A(10).log()
saved={a:ball(b) for a,b in re.findall(r'^(\S+) (\[.*?\])$',published('bounds'),re.M)}
def compare(name,x):
    assert x.overlaps(saved[name]),(name,x,saved[name])
    print(name,pretty(x))
for name,x in zip(['kappa','H','T','r','C','Cf','Cd'],[kap,H,te,r,C,Cs,Cd]):
    compare(name,x)
# Half-offset balls at dyadic centers. Bound via double angle.
S,F=A(0),A(0)
for i in range(8192,65536):
    x=A(2*i+1,1)/32768
    v=(2*x).cos()
    t=(2*x).sin()
    S=S.max(abs(-v+t/x+(v-1)/(2*x*x)).upper())
    F=F.max(abs((1-v)/x-t).upper()/2)
print('57344 cells |x^2 K|, |F| upper',S,F)
assert S<A('1.059') and F<A('.794')
def prim(x):return x.sin()**2/x-(2*x).sin()/2
witness=abs(prim(5*P/4)-prim(A(2)))
print('hat factor',pretty(witness))
assert witness>A('1.16')
for name,v,y,e in [('rough',C*r**2*121/100,'2.018e-39','1.421e-38'),
                   ('improved_rough',C*r**2*17/16,'1.772e-39','1.248e-38'),
                   ('TVone',Cs*397/500,'3.014e-53','2.122e-52'),
                   ('TVtwo',Cs*397/250,'6.028e-53','4.244e-52'),
                   ('unimodal',Cs*647/500,'4.912e-53','3.458e-52'),
                   ('smooth_scale',Cs,'3.796e-53','2.672e-52')]:
    compare(name+'_Y',v)
    compare(name+'_orders',orders(v))
    print('eta',pretty(v*176/25))
    assert v<A(y) and v*176/25<A(e)
def hazard(t):return A('2.588e-48')*(A(429)*t/500).exp()/t**2
U=159**4*(hazard(90)+A(429)/500/A(1).exp())/ts**3
cap=Cs*397/250*U
wide=Cs/3-cap*r.log()
for k,x in [('hazard158',hazard(158)),('hazard90',hazard(90)),('weight_height_upper',U),
            ('window_unit_line_Y',cap),('window_bounded_Y',wide),('window_bounded_orders',orders(wide))]:
    compare(k,x)
assert hazard(158)>7760000 and U<A('88.313') and cap<A('5.323e-51') and wide<A('1.673e-49')
# Convert n_gamma to m^-3 first
eta=2*kap*(A(10**7)/299792458)**3/410700000
print('GKS12 eta',pretty(eta))
amp=A(6)/10**10/eta
compare('GKS14_at_1e7',amp)
compare('GKS16_at_1e4',amp*10**3/(2*P)**3)
compare('GKS16_from_printed_14',10**4/(2*P)**3)
def f(x):
    t=acb(0,-2*x).sqrt()
    def j(n): return 2*t**(n+1)*(2*t).bessel_k(n+1)
    return (j(4).real-24)/(2*x)+j(3).imag-x*j(2).real
x0=A(1169)/100
compare('response_11.69',f(x0))
compare('Y_at_11.69',Cd*abs(f(x0)))
# Independent dyadic grid, second derivative majorant with 17/16 instead of 1.21.
x=A(1)/2
y=f(x)
peak=A(1)/8
upper=[A(1)/24,A(1)/24]
lower=[A(0),A(0)]
count=0
for end,d in [(16,512),(64,128),(256,32)]:
    h=A(1)/d
    while x<end:
        z=x+h
        v=f(z)
        err=A(51)/4*h*h/x
        peak=peak.max((abs(v).max(abs(y))+err).upper())
        for i,s in enumerate([1,-1]):
            upper[i]+=h/x*(((s*v).max(0)+(s*y).max(0))/2+err)
            lower[i]+=h/z*(s*(v+y)/2-err).max(0)
        x,y=z,v
        count+=1
    assert x==end
L=A(8).sqrt()
tail=(-A(512).sqrt()).exp()*(512*L**3+6*L**4+12*L**5/256)
assert tail<A('1.785e-6')
upper[0]+=tail
upper[1]+=tail+A(12)/256
peak=peak.max(tail+A(12)/256)
print('direct K3/K4/K5 mesh cells',count,'tail',pretty(tail))
print('peak upper, pos/neg upper, pos/neg lower',*[pretty(v) for v in [peak,*upper,*lower]])
single=peak*Cd
one=upper[0].max(upper[1])*Cd
hi=sum(upper)*Cd
lo=sum(lower)*Cd
print('single, one sign, abs upper, abs lower',*[pretty(v) for v in (single,one,hi,lo)])
us=ts/(16*10**12)
ue=te/(16*10**12)
loss=Cd*(ue**3*(-ue).exp()+A(17)/16*ue*(us**3/3+us**2))
print('finite band ue us, truncation + instantaneous abs budget',pretty(ue),pretty(us),pretty(loss))
assert ue>256
for val,ref in [(single,'1.836e-19'),(one,'1.757e-19'),(hi,'3.498e-19')]:
    assert (val+loss)*us.exp()<A(ref)
assert lo-loss*us.exp()>A('3.377e-19')
assert Cd*abs(f(x0))-loss*us.exp()>A('1.83389e-19') and (Cd*abs(f(x0))+loss)*us.exp()<A('1.83390e-19')
# Additional reference via contour quadrature, nonvalidated diagnostic
import mpmath as mp
mp.mp.dps=47
m=mp.mpf('11.69')
rot=mp.exp(-mp.j*mp.pi/4)
def integ(t):
    u=t*rot
    return rot*mp.exp(-u+2j*m/u)*(-m*u**2-1j*u**3+u**4/(2*m))
fq=mp.re(mp.quad(integ,[0,1,4,12,30,80,mp.inf]))-12/m
print('quadrature',fq)
assert abs(f(x0)-A(str(fq)))<A('1e-37')
# Rebuild the six yields from displayed inputs. Check inequalities used in the paper bootstrap.
gr=A('1.08')/A('.92')*(A('.16')/(A('.92')*A('.98'))).exp()
print('bootstrap growth',pretty(gr))
assert gr<2 and 2*(64*A('.012').exp()+A('.1')/10**8).sqrt()<17
for name,ceilings in [('helical',[('6.290e-57','4.428e-56'),('1.794e-54','1.263e-53')]),
                      ('decay',[('7.524e-57','5.297e-56'),('2.157e-54','1.519e-53')]),
                      ('large',[('6.293e-51','4.430e-50'),('1.790e-48','1.260e-47')])]:
    for k,sec in enumerate(published(name).split('PASS')[:2]):
        d={a:ball(v) for a,v in re.findall(r'(\w+) (\[.*?\])',re.search('^u .+$',sec,re.M)[0])}
        rr,j=d['rho_comoving'],d['J']
        afinal=ball(re.search(r'^1\.50+\s+(\[.*?\])',sec,re.M)[1])
        assert afinal>10000 and 0<j<A('.05') and j<rr/10**6 and 0<d['delta']<A('.078')
        assert abs(d['u'])<A('.001') and abs(d['up_over_H'])<A('.001')
        theta=(30*rr*10**10/(g*P**2)).sqrt().sqrt()
        sph=theta*2435323*10**7/ts
        ent=4*rr*10**10/(3*theta)
        Y=kap*2*272*j/(ent*sph**2)
        assert sph.overlaps(d['a_sph']) and ent.overlaps(d['entropy']) and sph>afinal
        assert Y.overlaps(d['Y_bound']) and (Y*176/25).overlaps(d['eta_bound'])
        assert Y<A(ceilings[k][0]) and Y*176/25<A(ceilings[k][1])
        print(name,16*k-8,'J, Y, eta, gap',*[pretty(v) for v in [j,Y,Y*176/25,orders(Y)]])
print('constants PASS')
