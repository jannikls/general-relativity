"""Reconstruct in Q by evaluating folded polynomials and interpolating in y.
Repeat with Arb zeta moments. Enclose roots by dyadic sign bisection."""
from flint import fmpq as Q, fmpq_poly as P, arb as R, ctx
from math import factorial

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

x=P([0,1])
def moments(n,ferm):
    b=abs(Q.bernoulli(n+1))/(2*(n+1))
    return b*(1-Q(1,2**n) if ferm else 1)
def evaluate(a,t,kind,balls=False):
    ferm=kind=='weyl'
    ms=[Q(1,2)] if ferm else [0,1] if kind=='light' else [0,1,2]
    def integrand(m):
        s=x+a*m
        if ferm:return s**2*x*(x*x+Q(1,4))
        d=(1-t if m==0 else 1+t/2 if abs(m)==1 else Q(0))
        if kind=='light':return (4*d/9)*s**3*x*x*(1+x*x)
        h=(1-t if m==0 else 1-t/2 if abs(m)==1 else 1+t)
        cross=(3 if kind=='reverse' else -3)*m*a*t*x if abs(m)==1 else P([])
        return s**3*x**2*(1+x*x)*((4+x*x)*d+(s*s+(4-m*m)*a*a)*h+cross)/9
    ans=R(0) if balls else Q(0)
    for m in ms:
        p=integrand(m)
        if m:
            other=integrand(-m)
            require(p(-x)==-other)
            # Negative interval is integrated by exact polynomial primitive.
            strip=p.integral()(0)-p.integral()(-a*m)
            ans+=(-strip if ferm else strip)
            p+=other
        for n,b in enumerate(p.coeffs()):
            if b==0:continue
            require(n%2==1)
            q=moments(n,ferm)
            if balls:
                v=R(n+1).zeta()*factorial(n)/(2*R.pi())**(n+1)
                if ferm:v*=1-Q(1,2**n)
                require(v.contains(q))
                ans-=v*b
            else:ans-=b*q
    return ans
def interpolate(t,kind,deg):
    nodes=[Q(j,2) for j in range(deg+1)]
    poly=P([]); balls=[R(0) for _ in nodes]
    for a in nodes:
        basis=P([1])
        for b in nodes:
            if a!=b:basis=basis*(x-b*b)/(a*a-b*b)
        exact=evaluate(a,t,kind); value=evaluate(a,t,kind,True)
        require(value.contains(exact))
        poly+=basis*exact
        for i,k in enumerate(basis.coeffs()):balls[i]+=k*value
    for i,b in enumerate(balls):
        require(b.contains(poly[i]) and b.rad()<R('1e-59'))
    for a in [Q(3,10),Q(19,20),Q(13,7)]:require(poly(a*a)==evaluate(a,t,kind))
    return poly,balls
def horner(co,y):
    v=R(0)
    for u in co[::-1]:v=v*y+u
    return v
def solve(name,poly,co=None):
    if poly is not None:
        co=poly.coeffs()
        seq=[1 if k>0 else -1 for k in co if k]
        require(seq[0]<0<seq[-1] and sum(a!=b for a,b in zip(seq,seq[1:]))==1)
    def sign(y):
        z=horner(co,y)
        return 1 if z>0 else -1 if z<0 else 0
    lo=R(0);hi=R(4)
    require(sign(lo)==-1 and sign(hi)==1)
    for i in range(206 if ctx.prec==256 else 426):
        mid=(lo+hi)/2
        k=sign(mid)
        require(k)
        if k<0:lo=mid
        else:hi=mid
    y=lo.union(hi); al=y.sqrt(); l=(y/(1+y)).sqrt()
    require(horner(co,y).contains(0) and l.rad()<R('1e-60'))
    print(name,'y',y.str(59),'alpha',al.str(59),'lambda',l.str(59))
    if poly is not None:
        for label,v in [('y',y),('lambda',l)]:
            k=int((v*10**55).floor().unique_fmpz()); u=Q(k,10**55); w=Q(k+1,10**55)
            f=(lambda q:q) if label=='y' else (lambda q:q*q/(1-q*q))
            require(poly(f(u))<0<poly(f(w)))
            print('BRACKET',name,label,k,k+1,'/ 10^55')
    return l
def main():
    ctx.threads=1
    for bits in (256,512):
        ctx.prec=bits
        print('precision',bits)
        ps={}
        for name,k,t,d in [('avg','em',0,5),('pole','em',1,5),('equator','em',Q(-1,2),5),
                           ('neutrino','weyl',0,3),('light_avg','light',0,4),
                           ('light_pole','light',1,4),('light_equator','light',Q(-1,2),4),
                           ('wrong','reverse',1,5)]:
            ps[name],b=interpolate(Q(t),k,d)
            print(name,ps[name].coeffs(),'max coefficient radius',max(v.rad() for v in b).str(4))
        A=ps['avg'];B=ps['pole']-A
        require(A-B/2==ps['equator'])
        print('F2',B.coeffs(),'F_equator(1)',ps['equator'](1))
        require(B==P([0,Q(-113,3780),Q(-31,324),Q(1,270),Q(641,3780),Q(205,2268)]))
        require(A==P([Q(-59,5544),Q(-223,3240),Q(-1457,11340),Q(1,135),Q(671,3780),Q(52,567)]))
        require(ps['neutrino']==P([Q(-457,80640),Q(-17,3840),Q(1,768),Q(1,3840)]))
        sol={name:solve(name,p) for name,p in ps.items()}
        require(sol['pole']<sol['avg']<1/R(2).sqrt()<sol['equator']<sol['neutrino'])
        require(sol['pole']<sol['wrong']<sol['avg'])
        last=R(0)
        for th in [0,15,30,45,'magic',60,75,90]:
            t=R(0) if th=='magic' else (3*(R.pi()*th/180).cos()**2-1)/2
            val=solve('latitude_'+str(th),None,[A[i]+B[i]*t for i in range(6)])
            require(last<val)
            last=val
        for a in [0,Q(1,2),Q(3,4),Q(93,100),Q(97,100),1,Q(6,5)]:
            print('sample',a,*(R(ps[m](a*a)).str(10) for m in ('pole','avg','equator')))
        print('PASS cones',bits)
if __name__=='__main__':main()
