"""Kinnersley-frame differential algebra for Kerr. No fitted inputs."""
__author__ = "Jannik Schilling"
from functools import cache
from itertools import product
import sympy as sp

class Expr:
    """Straight-line form. Quotients occur only by background factors."""
    def __init__(self,op,*args):
        self.op,self.args=op,args
    def __add__(self,y):
        if y==0: return self
        return node('+',self,y)
    __radd__=__add__
    def __neg__(self): return self*(-1)
    def __sub__(self,y): return self+(-y)
    def __rsub__(self,y): return -self+y
    def __mul__(self,y):
        if y==0: return 0
        if y==1: return self
        return node('*',self,y)
    __rmul__=__mul__
    def __truediv__(self,y): return self*inv(y)
    def __rtruediv__(self,y): return inv(self)*y
    def __pow__(self,n):
        return 1 if n==0 else self*self**(n-1)

node=cache(Expr)
def inv(x): return node('/',1,x)
names='r A W E x u R Rp S St H Ht'
r,A,W,E,x,u,R,Rp,S,St,H,Ht=[node('var',v) for v in names.split()]
# A=ia, W=i omega, x=cos theta, u=sin theta, E=angular A_{-2}
G,B=r+A*x,r-A*x
D=r*r-2*r-A*A
Z=G*B
m=2
P=m/u+A*W*u
K=(r*r-A*A)*W-A*m
lam=E-4+(A*W)**2+2*m*A*W
def angular(s,Y,Yt):
    return -x/u*Yt+(((m+s*x)/u)**2-(A*W*x)**2-2*s*A*W*x-E+2)*Y
# A_s=E-2-s, hence s+A_s=E-2
rules=[{r:1,R:Rp,Rp: -6*(r-1)/D*Rp+((K*K+4*(r-1)*K)/D-8*W*r+lam)/D*R},
       {x:-u,u:x,S:St,St:angular(-2,S,St),H:Ht,Ht:angular(2,H,Ht)}]
@cache
def diff(f,k):
    if not isinstance(f,Expr): return 0
    if f.op=='var': return rules[k].get(f,0)
    a,b=f.args
    if f.op=='+': return diff(a,k)+diff(b,k)
    if f.op=='*': return diff(a,k)*b+a*diff(b,k)
    return -diff(b,k)*f*f

# BL coordinates (t,r,theta,i phi). Frame (l,n,sqrt(2)m,sqrt(2)mbar)
frame=[[(r*r-A*A)/D,1,0,A/D],[(r*r-A*A)/(2*Z),-D/(2*Z),0,A/(2*Z)],
       [A*u/G,0,1/G,-1/(u*G)],[-A*u/B,0,1/B,1/(u*B)]]
I=range(4)
def d(i,f,n=0):
    t,p,q,v=frame[i]
    return p*diff(f,0)+q*diff(f,1)+n*(-W*t+m*v)*f
dual=[[D/(2*Z),node('/',1,2),0,D*A*u*u/(2*Z)],
      [1,-Z/D,0,A*u*u],[A*u/(2*B),0,G/2,-u*(r*r-A*A)/(2*B)],
      [-A*u/(2*G),0,B/2,u*(r*r-A*A)/(2*G)]]
# +--- null metric. Paired index is i xor 1
scale=[1,1,-2,-2]
up=[1,1,-inv(2),-inv(2)]
@cache
def bracket(i,j,k):
    if i==j: return 0
    if i>j: return -bracket(j,i,k)
    return scale[k]*sum(dual[k^1][b]*(d(i,frame[j][b])-d(j,frame[i][b])) for b in I)
@cache
def conn(i,j,k):
    b=k^1
    return (bracket(i,j,b)-bracket(j,b,i)+bracket(b,i,j))*up[k]*inv(2)

def metric(mirror):
    # ORG reconstruction, Ma & Yang (33), with the reflected angular solution
    h=[[0]*4 for _ in I]
    for e,g,b,Y,j in [(1,G,B,S,3),(-1,B,G,H,2)]:
        if e==-1 and not mirror: continue
        def rad(f): return diff(f,0)+(K+4*(r-1))/D*f
        def ang(f,k): return diff(f,1)+(k*x/u-e*P)*f
        F=R*Y
        T=ang(F,2)
        h[0][0]+=g*g/2*(ang(T,1)+2*e*A*u/g*T)
        h[j][j]=D**2*g**2/(2*b**2)*(rad(rad(F))-2/g*rad(F))
        h[0][j]=h[j][0]=-D*g*g/(2*b)*(-2*A*A*u*x/Z*rad(F)+rad(T)-2*r/Z*T)
    return h

def raw(h,linear=False):
    # Ric(g+h)-Ric(g) from the exact difference of connections
    @cache
    def nab(i,j,k):
        return d(i,h[j][k],1)-sum(conn(i,j,p)*h[p][k]+conn(i,k,p)*h[j][p] for p in I)
    @cache
    def C(a,i,j):
        if i>j: return C(a,j,i)
        b=a^1
        return up[a]*inv(2)*(nab(i,j,b)+nab(j,i,b)-nab(b,i,j))
    @cache
    def Q(a,i,j):
        return -up[a]*sum(h[a^1][p]*C(p,i,j) for p in I)
    def grad(F,k,a,i,j,n):
        return d(k,F(a,i,j),n)+sum(conn(k,p,a)*F(p,i,j)-conn(k,i,p)*F(a,p,j)
                                     -conn(k,j,p)*F(a,i,p) for p in I)
    def ric(i,j):
        F,n=(C,1) if linear else (Q,2)
        v=sum(grad(F,a,a,j,i,n)-grad(F,j,a,a,i,n) for a in I)
        if linear: return v
        return v+sum(C(a,a,b)*C(b,j,i)-C(a,j,b)*C(b,a,i) for a,b in product(I,repeat=2))
    if linear: return [ric(i,j) for i in I for j in range(i,4)]
    return ric(1,1),ric(1,3),ric(3,3)

def source(mirror):
    nn,nb,bb=raw(metric(mirror))
    mu=-D/(2*Z*B)
    mub=-D/(2*Z*G)
    tau_b=A*u/Z
    pi=A*u/(B*B)
    def thorn(f,p,q):
        return d(1,f,2)-(p*(mu+(r-1)/(2*Z))+q*(mub+(r-1)/(2*Z)))*f
    def eth(f,p,q):
        return d(3,f,2)+((p-q)*x/(2*u*B)-p*pi)*f
    # sqrt(2)-scaled angular derivatives. rho'=-mu, tau'=-pi.
    v=thorn(nb,-2,0)+2*mub*nb-eth(nn,-2,-2)+tau_b*nn
    w=eth(nb,-2,0)-2*tau_b*nb-thorn(bb,-2,2)-mub*bb
    return Z*B**4/2*(eth(v,-3,-1)+(4*pi-tau_b)*v+thorn(w,-3,1)+(4*mu+mub)*w)

def program(out):
    lines=[]
    @cache
    def emit(f):
        if not isinstance(f,Expr): return str(f)
        if f.op=='var': return f.args[0]
        a,b=map(emit,f.args)
        if f.op=='/' and b=='2': return 'half'
        key='v'+str(len(lines))
        lines.append((key,a,f.op,b))
        return key
    return lines,[emit(f) for f in out]

def evaluate(out):
    lines,ends=program(out)
    code='def run('+names.replace(' ',',')+',half):\n'
    code+=''.join(f' {k}={a}{op}{b}\n' for k,a,op,b in lines)
    env={}
    exec(code+' return ['+','.join(ends)+']',env)
    return env['run']

if __name__=='__main__':
    for mirror in (False,True):
        expr=raw(metric(mirror),True)
        print(len(program(expr)[0]),len(program([source(mirror)])[0]))
        z=evaluate(expr)(*map(sp.Rational,[5,1,2,7,'3/5','4/5',3,4,5,6,7,8,'1/2']))
        print(z)
