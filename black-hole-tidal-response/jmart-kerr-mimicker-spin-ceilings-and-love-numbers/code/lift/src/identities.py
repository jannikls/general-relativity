"""Point-independent rational seed equations, with y=i phi.
The linear coefficient is divided by (1-c^2)^(m/2) exp(m y).
"""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys,time
import sympy as s
import seed
from sympy.polys.fields import field
K,x,c=field('x,c',s.QQ)
d=x*x-1;u=1-c*c;F=x*x+3-4*c*c
z=K.zero;one=K.one
def conv(t):return K.from_expr(t)
def dif(a,i):return a.diff([x,c][i]) if i<2 else z
def wave(a,i):return a.diff(x) if i==0 else a.diff(c)-m*c*a/u if i==1 else m*a
def divergence(A):
    return (d*A[0]).diff(x)+wave(u*A[1],1)-m*A[2]*F/(d*u)
def sigma(j,l,branch):
    A=seed.field(m,j,l,branch)
    D={(i,k):conv(t) for (i,k),t in A.todok().items()}
    perm=seed.perm
    cnt=0
    for i in range(8):
        for k in range(8):
            vals=[z,z,z]
            for a in range(8):
                r=base.get((perm[i],perm[a]),z)
                b=D.get((perm[i],perm[a]),z)
                p=D.get((a,k),z)
                q=base.get((a,k),z)
                if (r and p) or (b and q):
                    for y in range(3):vals[y]+=r*wave(p,y)+b*dif(q,y)
            if any(vals):
                assert not divergence(vals),(i,k,j)
                cnt+=1
    print('sigma',m,j,l,branch,cnt,flush=True)
class Dual:
    def __init__(self,a,b=z):self.a=K(a);self.b=K(b)
    def __add__(self,q):
        if not isinstance(q,Dual):q=Dual(q)
        return Dual(self.a+q.a,self.b+q.b)
    __radd__=__add__
    def __neg__(self):return Dual(-self.a,-self.b)
    def __sub__(self,q):return self+(-q)
    def __mul__(self,q):
        if not isinstance(q,Dual):q=Dual(q)
        return Dual(self.a*q.a,self.a*q.b+self.b*q.a)
    __rmul__=__mul__
    def inv(self):return Dual(1/self.a,-self.b/(self.a*self.a))
    def diff(self,i):return Dual(dif(self.a,i),wave(self.b,i))
def gravity(j,branch):
    from json import loads
    tab=loads((seed.base/('seed_'+('m1' if m==1 else '')+'s2.json')).read_text())[['up','um'][j]]
    w=((x-1)/(x+1))**(m*branch)
    a=[z]*8
    for g,i,p,q,r in tab:
        if g==branch:a[i]+=conv(s.Rational(r))*x**p*c**q
    a=[w*i*b for i,b in zip(a,[1,1,d**-2,(u*d)**-1,d**-1,u**-2,u**-1,-1])]
    U=Dual(x+2*c,a[0]);V=Dual(x-2*c,a[1]);f=U*V+3
    r=range(3);diag=[F/d,F/u,-d*u]
    mat=[[a[t] for t in row] for row in [[2,3,4],[3,5,6],[4,6,7]]]
    G=[[Dual(diag[i] if i==k else z,mat[i][k]) for k in r] for i in r]
    inv=[[Dual(1/diag[i] if i==k else z,-mat[i][k]/(diag[i]*diag[k])) for k in r] for i in r]
    gam={(l,i,k):sum(inv[l][a]*(G[a][i].diff(k)+G[a][k].diff(i)-G[i][k].diff(a)) for a in r)*s.Rational(1,2) for l in r for i in r for k in r}
    for i in r:
        for k in range(i,3):
            R=sum(gam[l,i,k].diff(l)-gam[l,i,l].diff(k)+sum(gam[p,p,l]*gam[l,i,k]-gam[p,k,l]*gam[l,i,p] for p in r) for l in r)
            eq=R+(U.diff(i)*V.diff(k)+U.diff(k)*V.diff(i))*3*f.inv()*f.inv()
            assert not eq.a and not eq.b,(m,j,branch,i,k)
    for A,B in [(U,V),(V,U)]:
        eq=sum(inv[i][k]*(f*(A.diff(i).diff(k)-sum(gam[l,i,k]*A.diff(l) for l in r))-B*2*A.diff(i)*A.diff(k)) for i in r for k in r)
        assert not eq.a and not eq.b
    print('gravity',m,j,branch,'8 rational identities',flush=True)
if __name__=='__main__':
    base={(i,j):conv(t) for (i,j),t in seed.M.todok().items()}
    start=time.monotonic();m=int(sys.argv[1])
    for j in range(2):
        for branch in [1,-1]:gravity(j,branch)
    for j in range(2,16):
        for l in ([2,1] if m==1 else [2]):
            for branch in ([1,-1] if m==2 else [1]):sigma(j,l,branch)
    print('COMPLETE',time.monotonic()-start)
