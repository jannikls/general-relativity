"""First Weyl variation in an exact quadratic field, no floating point comparisons."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

nu=Q(1,128)
D=1+9*nu**2/4
class F:
    def __init__(self,x=0,y=0):
        self.x=Q(x)
        self.y=Q(y)
    def __add__(self,o):
        if not isinstance(o,F):o=F(o)
        return F(self.x+o.x,self.y+o.y)
    __radd__=__add__
    def __neg__(self):return F(-self.x,-self.y)
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return (-self)+o
    def __mul__(self,o):
        if not isinstance(o,F):o=F(o)
        return F(self.x*o.x+D*self.y*o.y,self.x*o.y+self.y*o.x)
    __rmul__=__mul__
    def __truediv__(self,q):return self*Q(1,q)
    def interval(self):
        scale=10**30
        l=isqrt(D.numerator*scale**2//D.denominator)
        return sorted([self.x+self.y*Q(i,scale) for i in [l,l+1]])
    def floor(self):
        a,b=self.interval()
        return min(abs(a),abs(b)) if a*b>0 else 0

def check(w):
    u=Q(3,2)
    for j in w[::-1]:u=j+1/u
    S=[F(0,p/(1+u+u*u)-Q(1,3)) for p in [-u,1+u,u*(1+u)]]
    p=[x+Q(1,3) for x in S]
    I=range(3)
    def dot(v,w):return sum(x*y for x,y in zip(v,w))
    E=[nu**2/2+x*(1-x) for x in p]
    B=[3*nu*x/2 for x in S]
    W=dot(E,E)-dot(B,B)
    Z=dot(E,B)
    r=3*nu**2/2
    residual=dot(p,p)-1-r
    assert residual.x==residual.y==0
    dp=[nu**2/2-r*x for x in p]
    dn=[(-2*x-r)*nu for x in p]
    dE=[nu*dn[i]+(1-2*p[i])*dp[i] for i in I]
    dB=[]
    for i in I:
        j,k=(i+1)%3,(i+2)%3
        dB.append((dn[i]*(3*p[i]-1)+3*nu*dp[i]+(dn[j]-dn[k])*(p[k]-p[j]))/2)
    wt=4*(1+r)*W+2*dot(E,dE)-2*dot(B,dB)
    zt=4*(1+r)*Z+dot(dE,B)+dot(E,dB)
    # Differences of diagonal coefficients of wt*dZ - zt*dW
    pairs=[]
    for i in I:
        t=[int(j==i)-int(j==(i+1)%3) for j in I]
        h=2*dot(S,t)/(8+60*nu**2)
        de=[];db=[]
        for a in I:
            j,k=(a+1)%3,(a+2)%3
            Hess=-4*nu**2*(S[j]-S[k])*(t[j]-t[k])/(8+60*nu**2)
            de.append(-2*Hess+10*nu**2*h+(1-2*p[a])*(t[a]-6*h*S[a]))
            db.append(-3*nu*t[a]/2-8*h*B[a])
        dw=2*dot(E,de)-2*dot(B,db)
        dz=dot(de,B)+dot(E,db)
        pairs.append(wt*dz-zt*dw)
    return wt.floor(),min((E[i]-E[(i+1)%3]).floor() for i in I),min(z.floor() for z in pairs)

if __name__=='__main__':
    for w in product((1,2),repeat=3):
        v=check(w)
        assert all(x>y for x,y in zip(v,[Q(59,100),Q(68,1000),Q(24,10000)]))
    print("PASS 8 exact Weyl first variations, 24 strict gaps")
