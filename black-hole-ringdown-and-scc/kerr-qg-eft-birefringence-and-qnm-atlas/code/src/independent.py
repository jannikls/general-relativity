"""Independent table checks, reduction and numerical cross-checks. Run on a numerical host."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,csv,json,math,sys,resource
import numpy as np
from scipy.interpolate import make_interp_spline,PchipInterpolator
from scipy.special import ndtr
from scipy.optimize import bisect
import sympy as s
import flint
def ok(v,*info):
    if not v:raise RuntimeError(info)
def read(n):return json.loads(Path('cert/'+n+'.json').read_text())
def zero(q):
    ok(s.cancel(q)==0,q)
r,x,b,k,a,w,d,h,E,L=s.symbols('r x b K a w d h E L')
R=(r*r+a*a-a*b)**2-(r*r-2*r+a*a)*(b-a)**2
spin=x*(3-x*x)/2
impact=x*(3+x*x)/2
zero(R.subs({a:spin,b:impact})-r*(r-x*x)**2*(r+2*x*x))
# Differentiate equatorial inverse-metric symbol at fixed m=L, not along the orbit family.
C=((L-a*E)**2-((r*r+a*a)*E-a*L)**2/(r*r-2*r+a*a))/r**2
der=s.cancel(C.diff(E).subs({E:1,L:impact,a:spin,r:x*x}))
zero(der+2*(x*x+3)/(x*x-1))
W=(r*r+2*a*a-2*a*b).subs({r:x*x,a:spin,b:impact})
# Raw transverse derivative on the ring with parallel correction, V=0.
Z=-s.Rational(15,2)*(7*W**2/x**4-2*W-x**4)/x**14
P=7*r*r-30*r+31
zero(Z+s.Rational(15,2)*P.subs(r,x*x)/x**10)
f3=s.cancel(24*Z/der/impact)
f4=s.cancel(-1152*x**12/x**20/der/impact**3)
zero(f3-180*(x**2-1)*P.subs(r,x*x)/(x**11*(x*x+3)**2))
zero(f4-4608*(x*x-1)/(x**11*(x*x+3)**4))
print('fixed m derivative',der,'cubic',s.factor(f3),'quartic',s.factor(f4))
out=s.resultant(P,4*k-r*(3-r)**2,r)
print('resultant',out)
for u in s.solve(P,r):
    v=s.simplify(u*(3-u)**2/4)
    print(u,v,s.N(s.sqrt(v),23))
    ok(1<u<3 and 0<v<1)
    zero(343*v**2-282*v+31)
t=s.symbols('t')
near=R.subs({r:1+t*w,b:2+t*d,a:1-t**2*h}).expand().coeff(t,2)
print('near',near,'D',s.discriminant(near,w))
zero(3*near-(3*w-2*d)**2+d*d-6*h)
for numerator,goal in [(90*P.subs(r,1)*E**2,240*s.sqrt(3)*E),(576*E**4,192*s.sqrt(3)*E**3)]:
    zero(numerator/(s.sqrt(3)*E)-goal)
z,y,c=s.symbols('z y c')
zero(4*a*(a*x*x+b*y*y+c*x*y)-(2*a*x+c*y)**2-(4*a*b-c*c)*y*y)
amp=(a*(z+y)**2-b*(z-y)**2+2*s.I*t*(z*z-y*y)).expand()
zero(amp.coeff(z,2)-a+b-2*s.I*t)
print('chiral',amp,'eigengap squared',(a-b)**2+4*t*t)
ok(s.Poly(x**4-4*x**2+16,x).is_irreducible)
def num(u):return Q(u.strip('()'))
def imag(u):return 8*num(u.removesuffix('*x^3'))
for j,row in enumerate(read('beam'),61):
    p=Q(j,60); q=p*p
    ok(num(row['s'])==p and num(row['a'])==p*(3-q)/2)
    cc=180*(q-1)*(7*q*q-30*q+31)/(p**11*(q+3)**2)
    qq=4608*(q-1)/(p**11*(q+3)**4)
    A,B=row['channels'];N=num(B[0])
    ok(N and num(row['cubic'])==cc==num(A[1])/N==-imag(A[2])/N)
    ok(qq==num(row['quartic'])==2*num(A[3])/N==2*num(B[4])/N==-2*imag(A[5])/N)
    ok(num(A[4])==-num(B[3])==-num(A[3]) and all(num(v)==0 for v in [A[0],B[1],B[2],B[5]]))
ok(j==120)
for p,A,B,F,U,V,H in read('rays')['vertices']:
    v=Q(p)
    co=(1-v*v)/(1+v*v)
    ok(Q(A)==-num(B)==-imag(F)==2048*(1+((1+co)/2)**4+((1-co)/2)**4))
    ok(num(U)==num(V)==2048 and num(H)==0)
print('60 signed rational channels + 5 vertices PASS')
# Independent exact reconstruction of W, V^2 and the affine derivative from the saved coordinates.
def cm(u):return s.Rational(u[0])+s.I*s.Rational(u[1])
for j,row in enumerate(read('rays')['rays']):
    a,r,x,E,L,K=[s.Rational(row[n]) for n in ('a','r','x','E','L','K')]
    z=r-s.I*a*x;zb=z.conjugate()
    W=E*(r*r+2*a*a-a*a*x*x)-2*a*L
    U=1-x*x;D=r*r-2*r+a*a;S=r*r+a*a*x*x
    aa=s.Rational(1+j%5,7);bb=s.Rational(2+j%7,11)
    dr=1-U*(aa**2+bb**2)*D/S
    dx=-U*((aa-s.I*bb)/zb+(aa+s.I*bb)/z)
    V=zb*(dr+s.I*a*dx)
    zero(V*V.conjugate()-E*W+K*(1-1/z-1/zb))
    zero(cm(row['reduced'])-K*((W/E)/z**2*(7-8/z-7/zb)-1+1/z)/z**7)
    zero(cm(row['total_derivative'])+cm(row['reduced'])-(7*W**2/z**2-2*E*W-V**2-K/zb)/z**7)
    zero(cm(row['D2'])/(4*K*K)+15*s.Rational(1,2)*(7*W**2/z**2-V**2-K/zb)/z**7)
ok(j==64)
print('65 off-ring saved contractions PASS')
def pairs(y):return np.array([y[n] for n in ('half','plus','minus')])@np.array([1.,1j])
def get(n):
    rows={}
    for b in read(n):
        for y in b['modes']:
            k=b['spin'],y['l'],y['m']
            ok(k not in rows and k[0]==y['a'])
            rows[k]=y
    return rows
names=['allm','grid','analytic','final99','tight']
tables={n:get(n) for n in names+['repeat','stress','tighter','sharp','check','verify99']}
selected={k:n for n in names for k in tables[n]}
def dist(u,v):
    a,b=pairs(u),pairs(v);mod=np.vectorize(lambda x:abs(complex(x)));d=mod(a-b)
    for i in [1,4]:d[:,i]=np.minimum(d[:,i],abs(a+b)[:,i])
    return np.max(d,axis=0)
seen=set();mins=[];sensitivity=[];flags=[]
with open('cert/modes.csv') as fp:
    for row in csv.DictReader(fp):
        a,l,m=float(row['chi']),int(row['l']),int(row['m']);k=a,l,m
        name=selected[k];y=tables[name][k]
        ok(k not in seen and row['source']==name)
        seen.add(k)
        amps=pairs(y);ew=complex(*y['w'])
        ok(ew==complex(float(row['Re_w']),float(row['Im_w'])) and ew.imag<0)
        ok(np.all(np.isfinite(amps)) and np.max(abs(amps[0]-(amps[1]-amps[2])/2))<1e-13)
        ok(np.all(amps[1,[1,4]]==-amps[2,[1,4]]))
        for i,branch in enumerate(('half','plus','minus')):
            for j,op in enumerate(('C3','C2dual','AA','BB','AB')):
                u=complex(*[float(row['_'.join([branch,op,n])]) for n in ('Re','Im')])
                ok(u==amps[i,j])
        trial=('final99','tighter','verify99') if name=='tight' else ('sharp',) if name=='final99' else ('repeat','stress')
        spread=max((max(dist(y,tables[n][k])) for n in trial if k in tables[n]),default=None)
        ok((float(row['repeat_max_abs']) if row['repeat_max_abs'] else None)==spread,k,row['repeat_max_abs'],spread)
        sensitive=a==.99 and m<=0
        ok(row['quality']==('sensitive' if sensitive else 'numerical'))
        if sensitive:flags.append(k)
        if l==m==2:
            mins.append(abs(amps[0,0]))
            z=amps[1,0];sensitivity.append((a,z.real/ew.real/.02,-z.imag/ew.imag/.1))
ok(len(seen)==366 and seen==set(selected) and len(flags)==12)
full=[a for a in sorted(set(k[0] for k in seen)) if all((a,l,m) in seen for l in (2,3,4) for m in range(-l,l+1))]
ok(len(full)==15)
print('coverage',len(seen),full,len(flags),'min half',min(mins))
for i,j in [('stress','allm'),('tight','tighter'),('tight','final99'),('verify99','final99'),('sharp','final99')]:
    rows={k:dist(y,tables[j][k]) for k,y in tables[i].items() if k[0]==.99}
    for sel in (True,False):
        pick=[(max(z[2:]),k,z) for k,z in rows.items() if (k[2]<=0)==sel]
        if pick:print(i,j,'m<=0',sel,'worst',max(pick))
X,U,V=np.array(sensitivity).T
for f in [make_interp_spline,PchipInterpolator]:
    fit=f(X,np.column_stack([U,V]))
    grid=np.linspace(0,.99,1981);val=np.linalg.norm(fit(grid),axis=1)
    test=np.linspace(.835,.854,190001)
    q=np.linalg.norm(fit(test),axis=1)
    print(f.__name__,len(X),test[q.argmin()],q.min(),np.median(val),q.min()/np.median(val),grid[val.argmin()])
    ok(.109<q.min()/np.median(val)<.112 and len(X)==58)
# Independent Gaussian integral by completing the square and splitting at residual zero.
for row in read('outgoing'):
    a=row['a'];z=complex(*row['w'])
    for j,c in enumerate(row['response']):
        u,v=c[0]/z.real,-c[1]/z.imag
        if a==.853:print('at .853',j,u,v)
        if a!=.68:continue
        def integral(upto):
            total=0.
            pts=sorted({-upto,upto,max(-upto,min(upto,-.01/v))})
            for l,r in zip(pts,pts[1:]):
                dy=.10 if (l+r)*v/2+.01>0 else .09
                scale=1.64485363
                A=(u/.02)**2+(v/dy)**2;B=u/.02-.01*v/dy**2;C=1+(.01/dy)**2
                t=scale*math.sqrt(A)
                total+=math.exp(-.5*scale**2*(C-B*B/A))*(ndtr(t*(r-B/A))-ndtr(t*(l-B/A)))/t
            return total
        p=bisect(lambda w:integral(w)/integral(1)-.9,0,1)
        L=62.7*1.476625*p**(1/(4 if j<2 else 6))
        print('toy',j,p,L)
        ok(abs(L-read('summary')['illustrative_only'][j]['length_km'])<1e-6)
        if j==0:print('LISA',1e6*1.476625*(.01/abs(u))**.25)
print('PASS',resource.getrusage(0).ru_maxrss)
