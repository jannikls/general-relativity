"""Exact off-shell polynomial reduction and the Kasner response. """
from guard import archive, files
import sympy as s
from itertools import product
import json
I = range(3)
v = s.symbols('v1:4')
w = s.symbols('w1:4')
x = s.symbols('x1:4')
u = s.Symbol('u')
D = 1+u+u*u
p = [-u/D,(1+u)/D,u*(1+u)/D]
z = -s.prod(p)
def tf(a):
    return [s.expand(i-sum(a)/3) for i in a]
r = [(x[i]**2-(x[j]-x[l])**2)/2 for i,j,l in [(0,1,2),(1,2,0),(2,0,1)]]
R = s.expand(sum(r))
S = sum(v)
e = tf([r[i]/2-w[i]/2+S*v[i]-v[i]**2 for i in I])
b = [(x[i]*(v[j]+v[l]-2*v[i])+(x[j]-x[l])*(v[j]-v[l]))/2
     for i,j,l in [(0,1,2),(1,2,0),(2,0,1)]]
if not (s.expand(sum(e))==s.expand(sum(b))==0): raise AssertionError('symbolic.py check 21')
X = s.expand(8*sum(a*a-c*c for a,c in zip(e,b)))
Y = s.expand(16*sum(a*c for a,c in zip(e,b)))
J = -16*sum(a**3-3*a*c*c for a,c in zip(e,b))
at = dict(zip(v+w+x,p+[0]*6))
def kas(f):
    return s.factor(f.xreplace(at))
print('sympy',s.__version__,'R',R,'E', list(map(kas,e)))
for f,g in [(X,16*z),(Y,0),(J,48*z**2)]:
    if not (s.cancel(kas(f)-g)==0): raise AssertionError('symbolic.py check 30')
for i in I:
    if not (s.expand(x[i]*s.diff(R,x[i])-sum(x[a]*s.diff(R,x[a]) for a in I)/2+r[i])==0): raise AssertionError('symbolic.py check 32')
walls={}
for name,k,f in [('J',4,J),('X2',6,X**2),('Y2',6,Y**2)]:
    P = s.Poly(f,*x,*v,*w,domain=s.QQ)
    W = {}
    for exp,c in P.terms():
        a = exp[:3]
        if not (sum(a)%2==0 and sum(exp[:6])+2*sum(exp[6:])==k+2): raise AssertionError('symbolic.py check 39')
        W.setdefault(a,[]).append((*exp[3:],str(c)))
    walls[name]={','.join(map(str,a)):terms for a,terms in W.items()}
    print(name,'terms',len(P.terms()),'walls',len(W),'degree counts',
          {d:sum(sum(a)==d for a in W) for d in range(0,k+3,2)})
    f0 = kas(f)
    fv = [kas(s.diff(f,t)) for t in v]
    fw = [kas(s.diff(f,t)) for t in w]
    A = [s.factor(fv[i]+k*fw[i]) for i in I]
    rho = s.factor((sum(p[i]*A[i] for i in I)-f0)/2)
    L = [k*(a-f0) for a in A]
    src = [s.factor((a-sum(L)/2)/2) for a in L]
    g = s.factor(sum(src)/(1-k))
    h = [s.factor((p[i]*g-src[i])/k) for i in I]
    drift = [s.factor(h[i]-p[i]*g) for i in I]
    pressure = [s.factor(a/2+rho) for a in L]  # gauge variation gives 2(P_i-rho)
    for label,arr in [('F',[f0]),('rho',[rho]),('source',src),('g',[g]),('h',h),
                      ('drift',drift),('P',pressure),('trace',[sum(pressure)-rho]),
                      ('norm2shift',[2*sum(a*d for a,d in zip(p,drift))])]:
        print(label,*map(s.factor,arr),sep='  ')
    if not (s.cancel(g-sum(a*d for a,d in zip(p,h))-rho)==0): raise AssertionError('symbolic.py check 59')
    if not (s.cancel(sum(pressure)-(rho+(2-k)*f0/2))==0): raise AssertionError('symbolic.py check 60')
    if not (s.cancel(sum(a*d for a,d in zip(p,pressure))-(k+1)*rho)==0): raise AssertionError('symbolic.py check 61')
with open('walls.json','x') as out:
    json.dump(walls,out,indent=None,sort_keys=True)
    out.write('\n')
files('walls.json')
print('PASS')

