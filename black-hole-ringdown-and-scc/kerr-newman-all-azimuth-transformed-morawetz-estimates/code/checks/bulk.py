"""Independent direct-current check at a physical representative of each leaf.
Long double, ordinary power series in lambda=(s-s0)/sqrt(R0).
This is a numerical falsification test with exact-in-form angular minimization."""
from pathlib import Path
from itertools import product
import numpy as np
np.seterr(all='raise')
real=np.longdouble
def require(cond,why):
    if not np.all(cond): raise ArithmeticError(why)
class Series:
    __array_priority__=1000
    def __init__(self,a,b=0,c=0,d=0): self.v=(a,b,c,d)
    def __getitem__(self,i): return self.v[i]
    def derivative(self): return Series(self[1],2*self[2],3*self[3])
    def __neg__(self): return Series(*(-a for a in self.v))
    def __add__(self,r):
        if not isinstance(r,Series): return Series(self[0]+r,*self.v[1:])
        return Series(*(a+b for a,b in zip(self.v,r.v)))
    __radd__=__add__
    def __sub__(self,r): return self+(-r)
    def __rsub__(self,r): return (-self)+r
    def __mul__(self,r):
        if not isinstance(r,Series): return Series(*(a*r for a in self.v))
        return Series(*(sum(self[k]*r[t-k] for k in range(t+1)) for t in range(4)))
    __rmul__=__mul__
    def __pow__(self,p):
        w=Series(0,*(t/self[0] for t in self.v[1:]))
        w2=w*w
        return (1+p*w+p*(p-1)/2*w2+p*(p-1)*(p-2)/6*w2*w)*(self[0]**p)
    def __truediv__(self,r): return self*(r**(-1))
    def __rtruediv__(self,r): return self**(-1)*r

def samples():
    # Coordinates on the unit cube. Physical widths enter the first 3 slabs only.
    counts=0
    for line in Path('certificates/arm/256.tree').read_text().splitlines():
        s,c,index,path=line.split()
        s,c,index=map(int,(s,c,index))
        base=[((index//i)%4)/4 for i in [16,4,1]]
        todo=[(base,[.25]*3)]
        maxx=[2,2,4,1,1,1][c]
        while todo:
            start,width=todo.pop()
            node,path=path[0],path[1:]
            if node=='N':
                weights=[3*maxx/8,1,1] if c<=2 else [1]*3
                d=max(range(3),key=lambda j:width[j]*weights[j])
                half=width.copy()
                half[d]*=.5
                other=start.copy()
                other[d]+=half[d]
                todo.extend([(other,half),(start,half)])
                continue
            if node=='X': continue
            require(node=='A','unknown node')
            for n in range(1,54):
                t,D,k=[a+w/2**n for a,w in zip(start,width)]
                if c!=5 or t*k<=.5:break
            else:
                t,D,k=start
                D+=width[1]/2
            if c<=2: x=[0,2,4][c]+t*maxx
            elif c==3: x,D=8/t,D*t
            elif c==4: x,k=8/(D*t),k*t/2
            else: x=4/(D*k*t)
            require(x>0 and 0<D<1 and 0<=k<=1,(s,c,index))
            counts+=1
            yield s,c,x,D,k,0
        require(not path,'extra data')
    require(counts==71889,'incorrect count')
def edge():
    for s,D,k in product([1,-1,0],[2**-18,.5,1-2**-18],[0,2**-18,.5,1]):
        for x in [2**-20,1,2,8,8/D,2**24]:
            yield s,6,x,D,k,0
        if k and s<0:
            for branch in [1,2]:
                yield s,7,2/(D*k)**.5,D,k,branch
        yield s,8,1,D,k,3

def run(sign,arr,ids):
    c,x,D,k,side=arr.T
    q=1-D
    root=np.sqrt
    a=root(D*(1-k))
    kap=D*k
    lo,hi=np.ones_like(x),np.ones_like(x)*2
    for _ in range(70):
        r=(lo+hi)/2
        inc=r*r*(1+D+kap*(1+r))<4
        lo,hi=np.where(inc,r,lo),np.where(inc,hi,r)
    x=np.where(side==3,r,x)
    def R(y):return 4+y*(2*(1+D)+kap*y)
    scale=R(x)
    X=Series(x)
    # Solve X'=X sqrt(R0/R) by coefficient recursion.
    for i in range(1,4):
        rhs=X*(scale/R(X))**.5
        X=Series(x,*[rhs[t]/(t+1) for t in range(i)])
    L=(scale/R(X))**.5
    U=X/(X+2)
    T=2+D*X
    e=8/(3+root(9+16*q))
    factor=(X+2)**.5*R(X)**.25
    # Raw Liouville term from A''/A and uncombined spin-even gauge terms.
    spin=((X+1)*D/T-3*X*(X+2)*D*D/(4*T*T)-9*U/4)
    V0=factor.derivative().derivative()/factor+L*L*U*(2-q*e/T-spin)
    Vth=L*L*U
    Vnu=Vth*(e-2/T)
    amp=q*(1-k)/2
    Z=(X-r)/(X+r)
    G=amp/(2+D*(X-r)*Z)
    f0=Z*(1+Z/5)*(1+amp/2-G)
    bump=real(3)/5*a*a*(12*r*X/((X+2*r)*(X+8*r)))*L
    out=np.where(side==1,False,np.where(side==2,True,kap*x*x>4))
    n=0
    mins={}
    for m,omega in ids:
        w=a*omega
        tau=Series(np.ones_like(x))
        if sign==-1 and omega>0:
            peak=1/(2*(1+D+2*root(kap)))
            tau=1+out*((omega+2*m*a*peak)/(omega+2*m*a*X/R(X))-1)
        f=tau*f0
        h=f*G.derivative()-f0*tau.derivative()
        if sign==1 and omega>0: h=h+bump
        g=f.derivative()+h
        kinetic=2*f[1]+h[0]
        require(kinetic>=tau[0]*np.minimum(x,1/x)/4,'kinetic failure')
        V=V0+2*sign*m*w*X*L*L
        def drift(W): return (-f[0]*W[1]+h[0]*W[0])/tau[0]
        A=drift(V)-(g[2]+h[0]*scale*omega**2)/tau[0]
        mu=drift(Vth)
        J=abs(drift(Vnu))
        require(mu>=0,'angular drift')
        # Constraint on signed y=Q nu. Minimize over both half-lines exactly.
        slope={1:{1:-3.5,2:-7},-1:{1:2.75,2:real(31)/5},0:{0:-1}}[sign].get(m,-2*sign*m-4)
        lower=max(m*m-4,0)+slope*w
        beta=2*q/D
        rad=(real('1.5')+q*e/2)**2+q*(lower-2*sign*m*w*beta+beta*(beta+2)*w*w)
        opt=np.maximum(root(np.maximum(0,rad)),np.divide(q*J,2*mu,out=np.zeros_like(J),where=mu>0))
        require((mu!=0)|(J==0),'degenerate coupling')
        val=(A+mu*(lower+(opt*opt-rad)/q)-J*opt)/np.minimum(x,1)
        require(np.isfinite(val)&(val>real('1e-6')),(sign,m,omega,np.min(val)))
        for slab in np.unique(c):
            ii=np.where(c==slab)[0]
            idx=ii[np.argmin(val[ii])]
            if slab not in mins or mins[slab][0]>val[idx]:
                mins[slab]=(float(val[idx]),m,float(omega),float(x[idx]),float(D[idx]),float(k[idx]))
        n+=len(x)
    print('sign',sign,'points',len(x),'tests',n,'zero-frequency tests',len(x)*sum(t==0 for _,t in ids))
    for c in mins: print('slab',int(c),'min,m,omega,x,D,k',mins[c])
    return n
def main():
    print('longdouble significand fraction bits',np.finfo(real).nmant)
    data=np.asarray(list(samples())+list(edge()),dtype=real)
    total=0
    for sign in [1,-1,0]:
        modes=[0] if not sign else [1,2,3,4,5,6,7,17,100003]
        total+=run(sign,data[data[:,0]==sign,1:],list(product(modes,[real(v) for v in [0,2**-30,.0625,.125,.25]])))
    print('direct bulk challenges',total)
if __name__=='__main__':main()
