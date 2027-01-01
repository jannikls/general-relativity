"""Covariant quartic H on a Ricci-flat background, proper time response, Sturm counts."""
import sympy as s,json,platform
from cartan import require,cartan,dot
print('linux-a',s.__version__)
u,t=s.symbols('u tau',positive=True)
def same(a,b):
    d=s.cancel(s.expand(a-b))
    require(d==0,d)
D=1+u+u*u
p=[-u/D,(u+1)/D,u*(u+1)/D]
z=-s.prod(p)
e=[a*(1-a) for a in p]
T=[a.diff(u) for a in p]
B=u**3*(u-1)*(u+1)**3*(u+2)*(2*u+1)/D**5
same(sum(e),0);same(dot(e,e),2*z);same(sum(i**3 for i in e),-3*z**2)
same(4*D**3-27*u**2*(1+u)**2,(u-1)**2*(u+2)**2*(2*u+1)**2)
for k,F,M in [(4,48*z**2,[-48*(a*a-2*z/3) for a in e]),(6,256*z**2,[512*z*a for a in e])]:
    m=s.factor(dot(p,M));rho=s.factor(((k+1)*F-k*m/2)/2)
    same(rho, -8*z*(4-15*z) if k==4 else -1408*z*z)
    P=[s.factor((F+k*((s.S.Half-2*a)*b+m/2)-k*(k-1)*b/2)/2) for a,b in zip(p,M)]
    src=[s.factor(b+(k-2)*F/4) for b in P]
    g=s.factor(sum(src)/(1-k))
    h=[s.factor((a*g-b)/k) for a,b in zip(p,src)]
    same(sum(h),g);same(dot(p,h),g-rho);same(dot(p,P),(k+1)*rho)
    same(sum(P)-rho,(2-k)*F/2)
    same(dot(T,h),(24 if k==4 else -256)*B*dot(T,T))
    print('k',k,'m',m,'rho',rho,'g',g,'angular/B',s.cancel(dot(T,h)/dot(T,T)/B))
    for label,vec in zip(['P','source','h','d'],[P,src,h,[a-b*g for a,b in zip(h,p)]]):
        for i,v in enumerate(vec):
            f=s.cancel(v/z)
            num,den=map(lambda a:s.Poly(a,u),s.fraction(f))
            require(den.count_roots(1,s.oo)==0 and num.count_roots(1,s.oo)==int(k==4 and i==1))
            if k==4 and i==1: print(label,s.intervals(num,inf=1,eps=s.Rational(1,10**14)))
# At V=1 on vacuum, E_i=R_i0i0 and -B_i=(*R)_i0i0.
# X,Y from Cartan. Differentiate their proper scalars along the Einstein shell.
xs=s.symbols('x:3'); vs=s.symbols('v:3')
cyc=[(i,(i+1)%3,(i+2)%3) for i in range(3)]
r=[(xs[i]**2-(xs[j]-xs[l])**2)/2 for i,j,l in cyc]
S=sum(vs);K=dot(vs,vs)-S*S
sc,X,Y,J=map(s.expand,cartan(xs,vs,[-a for a in r]))
E=[r[i]+vs[i]*(S-vs[i]) for i in range(3)]
b=[(xs[i]*(S-3*vs[i])+(xs[j]-xs[l])*(vs[j]-vs[l]))/2 for i,j,l in cyc]
same(sc,K-sum(r));same(Y,-16*dot(E,b))
def prime(A):return sum(2*x*v*A.diff(x)-a*A.diff(v) for x,v,a in zip(xs,vs,r))
forces=json.load(open('evidence/forces.json'))
def energy(op):
    return sum(s.Rational(row[-1])*s.prod(v**i for v,i in zip(xs+vs,(*map(int,key.split(',')),*row[:-1])))
           for key,rows in forces[op]['energy'].items() for row in rows)
H=[]
for A,proj,name in [(X,dot(vs,E),'X2'),(Y,-dot(vs,b),'Y2')]:
    f=A**2+16*proj*(prime(A)-4*S*A)
    ref=energy(name)
    div,rem=s.div(s.expand(f-ref),K-sum(r),*xs,*vs,domain=s.QQ)
    same(rem,0)
    print('covariant 00 vs harmonic on entire GR shell',name,'remainder',rem)
    H.append(s.expand(f))
a=u*t
v=(a,1-a,u*u-a); x=(2*u*s.sqrt(1-t*t),s.S.Zero,s.S.Zero)
sub=dict(zip(xs+vs,x+v))
same((K-sum(r)).subs(sub),0)
for i in range(3):
    same(-2*u*(1-t*t)*v[i].diff(t),-r[i].subs(sub))
    same(-2*u*(1-t*t)*x[i].diff(t),2*v[i]*x[i])
q=u*u+u**-2
for f,c in zip([energy('J')]+H,[16*u**6*(4*q*q-15*q+2),256*u**8*(-3*q*q+14*q+56),256*u**8*(41*q+26)]):
    same(f.subs(sub).subs(t,0),c)
polys=[s.Poly(f.subs(sub).subs(u,2),t) for f in H]
for A,vals in zip(polys,[[-178827264,4018176,-405504],[0,13123584,0]]):
    require([A(i) for i in (-1,0,1)]==vals)
    print(A,'at -1,0,1',vals)
W=(polys[0]+polys[1]).exquo_ground(36864)
require(W.count_roots(-1,0)==W.count_roots(0,1)==1 and W.gcd(W.diff()).degree()==0)
print('W',W,'Sturm',W.count_roots(-1,1),'gcd',W.gcd(W.diff()))
print(s.intervals(W,inf=-1,sup=1,eps=s.Rational(1,10**14)))
print('PASS')
