"""Numerical audit, using the polar ODE and the source before integration by parts."""
if not __debug__: raise SystemExit("Use unoptimized Python")
import os, mpmath as mp
from pathlib import Path
if not os.environ.get('MODAL_TASK_ID'): raise SystemExit('Modal only')
mp.mp.dps=160
N=108
R=mp.mpf
nodes=list(zip(*mp.gauss_quadrature(N+12,'legendre')))
def require(test,info):
    if not test: raise ArithmeticError(info)
def profile(l,m,guess):
    a,d=abs(m-2),m+2
    b=(a+d)//2
    def series(e,j):
        p=[R(1-j),R(j)]
        for k in range(N):
            v=((b+k)*(b+k+1)-e)*p[k]+(a-d)*(k+1)*p[k+1]
            if k>0: v-=2*m*p[k-1]
            if k>1: v-=R(m*m)/4*p[k-2]
            p.append(v/((k+1)*(k+2)))
        return p
    def det(e):
        p,q=series(e,0),series(e,1)
        return p[-2]*q[-1]-p[-1]*q[-2]
    seed=mp.nint(guess*10)/10
    E=mp.findroot(det,(seed,seed+R('.01')),tol=R('1e-135'))
    require(abs(E-guess)<R('5e-81'),('witness',l,m,E))
    p,q=series(E,0),series(E,1)
    j=max([-1,-2],key=lambda j: abs(p[j])+abs(q[j]))
    f=[q[j]*x-p[j]*y for x,y in zip(p[:N],q[:N])]
    ev=lambda f,x: mp.polyval(f[::-1],x)
    def weight(x):return (1-x)**a*(1+x)**d
    norm=mp.sqrt(mp.fsum(g*weight(x)*ev(f,x)**2 for x,g in nodes))
    dot=mp.fsum(g*weight(x)*ev(f,x)*mp.jacobi(l-b,a,d,x) for x,g in nodes)
    require(dot!=0,'sign')
    f=[v*mp.sign(dot)/norm for v in f]
    def data(x):
        u,du=mp.polyval(f[::-1],x,derivative=True)
        ddu=ev([i*(i-1)*f[i] for i in range(2,N)],x)
        Q=1-x*x
        v=(a-d)/R(2)+b*x-m*(1+x*x)/2
        g=-Q*du+(v+2*x)*u
        dg=-Q*ddu+(v+4*x)*du+(b+2-m*x)*u
        return u,g,dg
    return E,[data(x) for x,_ in nodes]

spectra={}; levels={}; roots=[]
for line in Path('witness.txt').read_text().splitlines():
    m,l,g=line.split()
    m,l=int(m),int(l)
    E,samples=profile(l,m,R(g))
    spectra[l,m]=samples
    levels[l,m]=E
    roots.append(abs(E-R(g)))
print('power series N',N,'Gauss nodes',len(nodes),'decimal precision',mp.mp.dps)
print('25 eigenvalues max witness deviation',mp.nstr(max(roots),10))
def rate(m,l,k):
    b=max(2,m)
    terms=[]
    for (x,w),(y,g,gp),(h,d,dp) in zip(nodes,spectra[l,m],spectra[k,m][::-1]):
        Q=1-x*x
        t=1+1j*x
        z=1-1j*x
        # opposite profile, before its overall sign, has D=-d and D'=dp
        a=b*x-min(m,2)-m*(1+x*x)/2
        c=b*x+min(m,2)+m*(1+x*x)/2
        left=-Q*(1j*g+t*gp)+a*t*g
        right=-Q*(-1j*d+t*dp)-c*t*d
        terms.append(w*Q**b*z**5*(-4*(y*right+h*left)-12*t*g*d))
    return (-1)**(k-b)*mp.sqrt(15)*mp.fsum(terms)/128
B={(m,l,k):rate(m,l,k) for l,m in levels for k in range(max(2,m),7)}
print('smallest modulus',min(B,key=lambda k:abs(B[k])),mp.nstr(min(map(abs,B.values())),55))
def mode(l,m,s):
    E=levels[l,abs(m)]
    d=R(7*m*m-1)/4-E
    y=mp.sqrt(-d)
    h=y+R('.5')
    def T(j):
        a=(y+1j*j)**2
        return (a-R('.25'))*(a-R('2.25'))
    c=mp.re(T(m)*T(-m))
    rad=mp.sqrt(c)
    z=T(m if s>0 else -m)/rad
    return [E-s*(s+1),d,h.real,h.imag,-s-h.real,mp.sqrt(c-36*m*m),rad,z.real,z.imag]
checks={}
for (l,m) in levels:
    b=B[m,l,l]
    checks['D',l,m]=[b.real,abs(b/B[0,l,l])]
    for j in {m,-m}:
        for s in [-2,2]: checks['W',l,j,s]=mode(l,j,s)
for key,x in B.items():
    require(abs(x)>R('1e-20'),'zero')
    checks[('B',*key)]=[x.real,x.imag,abs(x)]
errors={k:[] for k in 'BDW'}
for line in Path('cert.txt').read_text().splitlines():
    kind,*items=line.split()
    n=2 if kind=='D' else 3
    key=(kind,*map(int,items[:n]))
    expected=checks.pop(key)
    for val,printed in zip(expected,items[n:],strict=True):
        err=abs(val-R(printed))*10**50
        require(err<R('.5'),(key,val,printed))
        errors[kind].append(err)
require(not checks,'coverage')
for kind,vals in errors.items():
    print(kind,len(vals),'numbers, maximum error in units of last place',mp.nstr(max(vals),14))
print('PASS independent 25 roots 90 W 105 B 25 D')
