"""Second interval calculation. Power basis in t, residual comparison, Bernstein hulls."""
from flint import arb as B,ctx
from math import comb
from decimal import Decimal as D,getcontext
from collections import defaultdict
ctx.prec=320
getcontext().prec=100
mix=dict(grav=(0,0,0,1),photon=(0,0,1,0),pg=(0,0,1,1),light=(0,3,1,1),full=(4,45,12,1),scalar=(1,0,0,0))
rows=defaultdict(list)
for row in open('evidence/moments.txt'):
    run,a,h,l,L,n,*data=row.split()
    if run=='main':
        rows[round(D(a),6),int(h)].append(list(map(D,data)))
tables=defaultdict(list)
fixed={}
for line in open('evidence/sources.txt'):
    f,k,x,*m=line.split()
    assert len(m)==17
    for j,u in enumerate(m):
        idx={'QA':[6],'HE':[23],'D':[6],'Q':[6,23]}[k]
        y=sum(c*r[i+j] for c,h in zip(mix[f],[0,1,2,4]) if c for r in rows[D(x),h] for i in idx)
        assert D(u)==(-y if k=='HE' else y)
    if k in ['QA','HE']:tables[f,k].append((B(x),list(map(B,m))))
    else: fixed[f,k,x]=list(map(B,m))
assert len(fixed)==84 and len(tables)==12 and all(len(v)==9 for v in tables.values())
print('Exact aggregation 192 x 17 decimals OK')
N=23
pi=B.pi()
def hull(a,b):return a.union(b)
def widen(a,e):return a+B(0,e.abs_upper())
def bern(p):
    n=len(p)-1
    v=[c/comb(n,j) for j,c in enumerate(p)]
    hull0=v[0]
    for k in range(1,n+1):
        v=[x+y for x,y in zip(v,v[1:])]
        hull0=hull(hull0,v[0])
    return hull0
def monomial(a,mu):
    s=(1-a*a).sqrt();v=s*s*(1-s)/(4*(1+s));q=s-v
    # In the monomial basis, L t^j = -2j(2j-1)t^(j-1) + (2j(2j+1)+q)t^j + v t^(j+1).
    z=[B(0)]*N
    for j,m in enumerate(mu):
        for k in range(j+1):
            z[j-k]-=(4*j+1)*m*(-1)**k*comb(2*j,k)*comb(4*j-2*k,2*j)/(2**(2*j)*pi)
    d=[q+2*j*(2*j+1) for j in range(N)]
    for j in range(N-1,0,-1):
        f=2*j*(2*j-1)/d[j]
        z[j-1]+=f*z[j];d[j-1]+=f*v
    z[0]/=d[0]
    for j in range(1,N):z[j]=(z[j]-v*z[j-1])/d[j]
    r=abs(v*z[-1]);e=r/q;ed=(N*r+v*e)/(6+q)
    return z,e,ed
def solve(a,mu):
    # Avoid wrapping when transforming uncertain high moments into powers.
    # Solve once at exact dyadic midpoints. Bound the operator/source change
    # directly in the sup norm using |P_l|<=1, then Markov on the residual.
    ac=a.mid();mc=[m.mid() for m in mu]
    z,_,_=monomial(ac,mc)
    s=(1-a*a).sqrt();v=s*s*(1-s)/(4*(1+s));q=s-v
    sc=(1-ac*ac).sqrt();vc=sc*sc*(1-sc)/(4*(1+sc))
    dq=abs(hull(s-sc,q-(sc-vc)))
    df=sum((4*j+1)*abs(m-mc[j]) for j,m in enumerate(mu))/pi
    res=abs(vc*z[-1])+df+dq*abs(bern(z))
    e=res/q
    return z,e,(2*N*N*res+v*e)/(6+q)
def interp(knots,a):
    # Newton divided differences and simultaneous differentiation
    x,m=zip(*knots)
    ds=list(m)
    for k in range(1,len(ds)):
        for i in range(len(ds)-1,k-1,-1):
            ds[i]=[(u-v)/(x[i]-x[i-k]) for u,v in zip(ds[i],ds[i-1])]
    p=ds[-1];dp=[B(0)]*17
    for i in range(len(ds)-2,-1,-1):
        dp=[u+(a-x[i])*v for u,v in zip(p,dp)]
        p=[u+(a-x[i])*v for u,v in zip(ds[i],p)]
    return p,dp
def endpoint(a,m,i):
    if i==1:return -m[0]
    z,e,_=solve(a,m)
    return widen(z[0] if i==2 else sum(z),e)
def isolate(tab,j):
    knots=lambda l:tab[max(0,min(5,l-1)):max(0,min(5,l-1))+4]
    vals=[endpoint(a,m,j) for a,m in tab]
    idx,=[l for l in range(8) if vals[l]<0 and vals[l+1]>0]
    l=tab[idx][0];r=tab[idx+1][0]
    for _ in range(61):
        a=(l+r)/2;y=endpoint(a,interp(knots(idx),a)[0],j)
        if y>0:r=a
        else:assert y<0;l=a
    a=hull(l,r)
    if j==1:return a,None
    z,e,ed=solve(a,interp(knots(idx),a)[0])
    sec=z[1:] if j==2 else [sum(z[k:]) for k in range(1,N)]
    return a,widen(bern(sec),ed)
def slopes(tab):
    lower=[]
    for j in range(8):
        t=max(0,min(j-1,5))
        a=hull(tab[j][0],tab[j+1][0])
        m,ma=interp(tab[t:t+4],a)
        assert ma[0]<0
        y,e,_=solve(a,m)
        u,r,_=solve(a,ma)
        s=(1-a*a).sqrt();q=s-s*s*(1-s)/(4*(1+s))
        # q_a affine in t, evaluate endpoints
        qa=abs(a/s)*hull(B(1),1-(s-s*s-s**3)/(2*(1+s)**2))
        value=widen(bern(u),r+abs(qa)*(abs(bern(y))+e)/q)
        assert value>0,(j,value)
        lower.append(float(value.lower()))
    return min(lower)
def certify(f,k,tab):
    low=slopes(tab)
    vals=[isolate(tab,j) for j in range(3)]
    p,b,e=[v[0] for v in vals]
    sign=1 if p<b and b<e else -1
    assert sign==1 or e<b and b<p
    assert all(sign*vals[j][1]>0 for j in (0,2))
    if f!='weyl':
        row,=[r.split('\t') for r in open('evidence/darwin.response.512') if r.startswith(f+' '+k+'\t')]
        for v,z in zip([p,b,e],[row[i] for i in [1,3,4]]):assert B(z).contains(v)
    print(f,k,'pole area equator',*(v.str(19) for v in [p,b,e]),'slope_min %.9g'%low,'secant_abs_min %.9g'%min(float(abs(vals[j][1]).lower()) for j in (0,2)))
for (f,k),tab in tables.items():certify(f,k,tab)
knots=[(B(x),fixed['scalar','D',x]) for x in ('0.871800','0.872700','0.873700')]
a=hull(knots[0][0],knots[-1][0])
z,e,_=solve(a,interp(knots,a)[0]);v=widen(bern(z),e)
print('scalar disputed range',v.lower().str(12),v.upper().str(12))
assert v<0
for (f,k,x),m in fixed.items():
    a=B(x);z,e,_=solve(a,m)
    if k=='Q':assert widen(bern(z),e)<0
    if (f,k,x)==('pg','D','0.872700'):
        assert widen(bern([(j+1)*u for j,u in enumerate(z[1:])]),solve(a,m)[2])>0
        l,r=B(0),B(90)
        for _ in range(68):
            b=(l+r)/2;t=(b*pi/180).cos()**2
            y=widen(sum(c*t**j for j,c in enumerate(z)),e)
            if y>0:l=b
            else:assert y<0;r=b
        print('pg cap degrees',hull(l,r).str(18))
        G=fixed[f,'Q',x]
        # Independent x^12 integral from monomial Legendre coefficients
        A=[G[0]]+[G[0]*B(1287)/100*sum(B((-1)**k*comb(2*j,k)*comb(4*j-2*k,2*j))/(2**(2*j)*(13+2*j-2*k)) for k in range(j+1)) for j in range(1,17)]
        changed=[d-g+u for d,g,u in zip(m,G,A)]
        p,b=endpoint(a,changed,0),endpoint(a,changed,2)
        assert p<0<b
        y,u,_=solve(a,A)
        assert widen(bern(y),u)<0
        print('fixed-T redistribution',p.str(15),b.str(15),'max yQ',widen(bern(y),u).upper().str(14))
print('42 fixed Q tests OK')
if __name__=='__main__' and __import__('os').path.exists('weyl.txt'):
    knots=[(B(w[0]),list(map(B,w[1:]))) for w in map(str.split,open('weyl.txt'))]
    assert len(knots)==9
    certify('weyl','QA',knots)
