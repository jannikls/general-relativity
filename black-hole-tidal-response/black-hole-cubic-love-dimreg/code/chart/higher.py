"""Interior Hessian test with axisymmetric Toda seed and m=+/-2 lapse probes.
All coefficients are in Q[x]. The amplitude is an ordinary power series."""
from four import Q,P,Matrix,leg,X,p,d,div,avg,one,zero,L
from functools import cache
from math import factorial
D=-p
@cache
def Y(l,m):
    return leg(l) if m==0 else D*d(d(leg(l)))
@cache
def norm(l,m):
    return avg(Y(l,m)**2)
@cache
def gaunt(i,j,l,m):
    return avg(Y(i,0)*Y(j,m)*Y(l,m))/norm(l,m)
def times(a,b,m):
    z={}
    for i,f in a.items():
        for j,g in b.items():
            for l in range(max(m,abs(i-j)),i+j+1):
                c=gaunt(i,j,l,m)
                if c:z[l]=z.get(l,zero)+c*f*g
    return z
def plus(a,b,t=1):
    for i,f in b.items():a[i]=a.get(i,zero)+t*f
def lin(v,l):
    rem=v;u=zero
    for j in range(v.degree(),-1,-1):
        den=(j+1)*(j+2)-L(l)
        if not den:
            assert not rem[j]
            continue
        g=X**j*(rem[j]/den)
        rem=rem-d(d(p*g))+L(l)*g
        u=u+g
    assert not rem
    return u
@cache
def vec(l,k):
    y=Y(l,2)
    a,b=(D*d(y),-2*div(y,D)) if not k else (-2*y,d(y))
    return a,b,(d(a)-2*b)/2+X*div(a,D),div(2*a-D**2*d(b),2*D)
@cache
def metric(i,a,b):
    _,_,u,v=vec(*a);_,_,w,t=vec(*b)
    return 2*avg(Y(i,0)*(u*w+v*t))
@cache
def current(i,j,a):
    z,w,_,_=vec(*a);g=Y(j,2)
    return avg(Y(i,0)*(z*d(g)-2*w*g))
def pairing(i,j,k):return gaunt(i,j,k,2)*norm(k,2)
def run(seed,probe,relabel=0,maxn=4):
    v=[{},{seed:d(leg(seed))}];E=[{0:one},v[1]]
    for n in range(2,maxn+1):
        G={}
        for i in range(1,n):plus(G,times(v[i],E[n-i],0),Q(i,n))
        v.append({l:lin(-d(d(p*g)),l) for l,g in G.items()})
        if n==3:plus(v[n],v[1],relabel)
        plus(G,v[n]);E.append(G)
    # eta=p*U. Delta eta+q eta''=0, with q=p E.
    U=[{probe:d(leg(probe))}]
    for n in range(1,maxn+1):
        rhs={}
        for i in range(1,n+1):
            plus(rhs,times(E[i],{j:d(d(p*g)) for j,g in U[n-i].items()},2),-1)
        U.append({j:lin(g,j) for j,g in rhs.items()})
    cur=[];shift=[]
    for n in range(maxn+1):
        # q d eta' - q' d eta = p^2 (E d U' - E' d U)
        basis=[(l,k) for l in range(2,n*seed+probe+3) for k in (0,1)]
        b={};J={}
        for a in basis:
            h=sum((p*(f*d(g)-d(f)*g)*current(i,j,a) for m in range(n+1)
                   for i,f in E[m].items() for j,g in U[n-m].items()),zero)
            if h:J[a]=h
            for m in range(1,n+1):
                for i,f in E[m].items():
                    for c,g in shift[n-m].items():h=h-2*metric(i,a,c)*f*g
            l=a[0]
            assert 2*metric(0,a,a)==L(l)*(L(l)-2)*norm(l,2)
            if h:
                assert l<=n*seed+probe
                b[a]=h/(2*metric(0,a,a))
        cur.append(J);shift.append(b)
    values=[]
    for n in range(maxn+1):
        total=zero
        for m in range(n+1):
            for a,f in shift[m].items():total=total+p*f*cur[n-m].get(a,zero)/2
            for r in range(n-m+1):
                for i,f in E[m].items():
                    for j,g in U[r].items():
                        for k,h in U[n-m-r].items():
                            total=total+pairing(i,j,k)*(d(d(p*f))*p*p*g*h-p*f*d(p*g)*d(p*h)/2)
        values.append(avg(total))
    print(seed,probe,'Hessian [0..4]',' '.join(map(str,values)),flush=True)
    return values
for seed,probe in [(2,2),(2,3),(3,2),(3,3)]:
    z=run(seed,probe)
    assert not z[0] and not z[1] and not z[3] and z[2] and z[4]
    import closed as cl
    a,b,c=cl.Lg(seed,0),cl.Lg(probe,2),cl.Lg(probe,-2)
    def lead(x):return (p*d(d(leg(x))))[x]
    def coef(x,m):return Y(x,m)[x]*(-1)**((x-m)//2)
    e=-lead(seed)*coef(seed,0)/4
    f=-lead(probe)*coef(probe,2)/(2*(L(probe)-2))
    match=4*e**2*f**2*cl.EEBB(a,b,a,c)
    assert z[2]==-match
    print("quartic normalized",match,"ratio",z[2]/match,flush=True)
    t=run(seed,probe,1)
    assert t[4]-z[4]==2*z[2]
    print("cubic seed redefinition shift",2*z[2])
# Spatial Ward identity on the complete unconverted 2323 block.
from four import ang,mode
from closed import Lg,EEBB
from itertools import product
def lower(l,m):
    if m==-l:return Q(0)
    F=ang((l,m))
    y=D*d(F)-(abs(m)+m)*X*F
    if m<=0:y=div(y,D)
    G=ang((l,m-1))
    v=div(y,G)
    assert v.degree()==0
    return v[0]
@cache
def bare(m):
    return Q(13,24)*EEBB(*[Lg(l,j) for l,j in zip(ls,m)])
ls=(2,3,2,3)
count=0;bad=0
for m in product(*(range(-i,i+1) for i in ls)):
    if sum(m)!=1:continue
    value=fault=Q(0)
    for i,(l,j) in enumerate(zip(ls,m)):
        if j==-l:continue
        y=m[:i]+(j-1,)+m[i+1:]
        t=lower(l,j)
        value+=t*bare(y)
        if y==(0,1,1,-2) or y==(0,-1,-1,2):fault+=t
    assert not value
    bad+=bool(fault);count+=1
assert bad
print('2323 lowering',count,'bare failures 0','selective unit faults',bad)
