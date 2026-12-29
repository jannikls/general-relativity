if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Independent background replay in the unphysical metric q=cos²(x) g."""
__author__ = "Jannik Schilling"
from functools import lru_cache
from itertools import product
from sympy import QQ
from sympy.polys.rings import ring

R,c,u,z,P=ring('c,u,z,P',QQ)
S,V=1-c*c,1-u*u
@lru_cache(None)
def power(a,d):
    return S**a*V**d

class Val:
    def __init__(self,p=R.zero,a=0,d=0):
        self.p,self.a,self.d=p,a,d
    def __bool__(self):return bool(self.p)
    def __neg__(self):return Val(-self.p,self.a,self.d)
    def __add__(self,h):
        if not h:return self
        if not self:return h
        a=min(self.a,h.a)
        d=min(self.d,h.d)
        def lift(x):
            if (x.a-a)%2:raise ValueError("parity")
            return power((x.a-a)//2,x.d-d)*x.p
        return Val(lift(self)+lift(h),a,d)
    __radd__=__add__
    def __sub__(self,h):return self+(-h)
    def __mul__(self,h):
        if not isinstance(h,Val):return Val(self.p*h,self.a,self.d)
        if not self or not h:return zero
        return Val(self.p*h.p,self.a+h.a,self.d+h.d)
    def dx(self):
        return Val(self.a*c*self.p-S*self.p.diff(c)+(1-c*z)*self.p.diff(z),self.a-1,self.d)
    def du(self):
        return Val(V*self.p.diff(u)-2*self.d*u*self.p,self.a,self.d-1)
    def trim(self):
        if not self:return zero
        a,d,p=self.a,self.d,self.p
        for f in (S,V):
            while True:
                q,r=divmod(p,f)
                if r:break
                p=q
                if f==S:a+=2
                else:d+=1
        return Val(p,a,d)
zero=Val()
I=range(4)
sq=list(product(I,repeat=2))
cube=list(product(I,repeat=3))
def verify(path):
    q,inv,conn,lower,lap={},{},{},{},{}
    for t in (q,inv):
        for i,j in sq:t[0,0,i,j]=zero
        t[0,0,0,0]=t[0,0,1,1]=Val(R.one)
    q[0,0,2,2],q[0,0,3,3]=Val(R.one,2,-1),Val(-R.one,2,1)
    inv[0,0,2,2],inv[0,0,3,3]=Val(R.one,-2,1),Val(-R.one,-2,-1)
    with open(path) as f:
        while line:=f.readline():
            n,k,r,i,j,a,b,d,count=map(int,line.split())
            rows=[next(f).split() for _ in range(count)]
            if r:continue
            if b< -2 or d%2:raise ValueError("weight")
            p=R.from_dict({tuple(map(int,row[:4])):QQ(row[4]) for row in rows})
            x=Val(p*c**(b+2),a,d//2)
            q[n,k,i,j]=q[n,k,j,i]=x
            y=-x if (i==0)!=(j==0) else x
            q[n,-k,i,j]=q[n,-k,j,i]=y
    for n in range(5):
        for k in range(-n,n+1,2):
            terms=[(a,b,n-a,k-b) for a in range(n+1) for b in range(-a,a+1,2) if abs(k-b)<=n-a]
            def D(t,i,*key):
                v=t.get((n,k,*key),zero)
                if i==0:return v*(3*k)+t.get((n-2,k,*key),zero)*QQ(-3663*k,2240)
                if i==1:return v.dx()
                if i==2:return v.du()
                return zero
            for i,j in sq:
                q.setdefault((n,k,i,j),zero)
            for i,j in sq:
                if n:
                    inv[n,k,i,j]=(-inv[0,0,i,i]*sum((q[a,b,i,l]*inv[g,h,l,j]
                        for a,b,g,h in terms if a for l in I),zero)).trim()
            for l,i,j in cube:
                lower[n,k,l,i,j]=(D(q,i,l,j)+D(q,j,l,i)-D(q,l,i,j))*QQ(1,2)
            for l,i,j in cube:
                conn[n,k,l,i,j]=sum((inv[a,b,l,m]*lower[g,h,m,i,j]
                                   for a,b,g,h in terms for m in I),zero).trim()
            lap[n,k]=(sum((inv[a,b,i,j]*conn[g,h,1,i,j]*Val(R.one,1)
                        for a,b,g,h in terms for i,j in sq),zero)*c
                        -inv[n,k,1,1]*c**2-inv[n,k,1,1]*(3*S)+(Val(3*R.one) if not n else zero)).trim()
            for i,j in sq:
                ric=sum((D(conn,l,l,i,j)-D(conn,i,l,l,j) for l in I),zero)
                ric+=sum((conn[a,b,l,l,m]*conn[g,h,m,i,j]-conn[a,b,l,i,m]*conn[g,h,m,l,j]
                          for a,b,g,h in terms for l,m in sq),zero)
                res=ric*c**2+conn[n,k,1,i,j]*Val(2*c,1)
                if not n and i==j==1:res-=Val(2*c**2)
                res+=sum((q[a,b,i,j]*lap[g,h] for a,b,g,h in terms),zero)
                if res:raise ArithmeticError("conformal Einstein",n,k,i,j)
        print('SymPy conformal check order',n,'zero for all',16*(n+1),'ordered components')
if __name__=='__main__':verify('metric.dat')
