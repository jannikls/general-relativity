"""Interior response from the weak action, using Legendre moments and
polynomial collocation. All angular profiles are polynomials after removing
(1-z^2)^(|m|/2) exp(m w)."""
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as Matrix, ctx
from functools import cache
from itertools import product, permutations, combinations
from math import factorial as fac,comb
ctx.threads=1
X=P([0,1]); p=X**2-1; zero=P([]); one=P([1])
def d(a):return a.derivative()
def div(a,b):
    v,r=divmod(a,b)
    assert not r
    return v
def L(n):return n*(n+1)
@cache
def leg(n):
    v=p**n
    for _ in range(n):v=d(v)
    return v/(2**n*fac(n))
@cache
def ang(t):
    n,m=t;m=abs(m)
    v=leg(n)
    for _ in range(m):v=d(v)
    return v*((-1)**((n-m)//2)/v[n-m])
def mode(label):return (int(label[1]),int(label[2:]))
@cache
def linear(label):
    l,m=mode(label)
    T=p*d(d(leg(l)));T=T/T[l]
    assert d(p*d(T))==L(l)*T+4*div(T,p)
    if label[0]=='B':return zero,zero,T
    k=(-4*div(T,p)).integral()
    k=k+(d(d(p*k))-L(l)*k)[0]/(L(l)-2)
    assert d(d(p*k))==L(l)*k
    return T,k,zero
def mean(poly):
    assert all(not poly[i] for i in range(1,len(poly),2))
    return sum((poly[i]/(i+1) for i in range(0,len(poly),2)),Q(0))
def avg(poly):
    return sum((poly[i]/(i+1) for i in range(0,len(poly),2)),Q(0))
@cache
def norm(t):return avg(ang(t)**2*(-p)**abs(t[1]))
@cache
def proj(a,b,curl=False):
    l,m=a;n,r=b
    u,v=ang(a),ang(b)
    if curl:
        poly=r*d(u)*v-m*u*d(v)
        cross=m*abs(r)-r*abs(m)
        if cross:poly=(-p)*poly+cross*X*u*v
    else:poly=u*v
    charge=m+r;ans={};delta=int(curl and cross!=0)
    for j in range(abs(l-n)+int(curl),l+n+1-int(curl),2):
        if j<abs(charge):continue
        y=(j,charge)
        val=avg(poly*ang(y)*(-p)**((abs(m)+abs(r)+abs(charge))//2-delta))/norm(y)
        if val:ans[j]=val
    test=sum((c*ang((j,charge)) for j,c in ans.items()),zero)
    assert test==poly*(-p)**((abs(m)+abs(r)-abs(charge))//2-delta)
    return ans
@cache
def radial(A,l,B,n,j):
    # Solve all independent projected equations with a redundant sample
    # grid and verify polynomial identities afterwards.
    f,k,s=linear(A+str(l)+'0');g,r,t=linear(B+str(n)+'0')
    W=l+n;D=L(j);q=Q(L(l)+L(n)-D,2)
    def residual(F,K,H,U):
        if A!=B:
            return [d(p*d(U))-D*U+d(p*(k*d(t)+r*d(s)))-8*(d(f)*t+d(g)*s)-4*div(U+k*t+r*s,p)]
        rows=[d(p*d(F)+K-H/2+p*(k*d(g)+r*d(f))+8*s*t)-D*F,
              d(p*(d(k*r)-d(K)))+X*d(H)+D*H/2-4*d(F)-p*(d(k)*d(r)+4*(d(f)*d(g)+d(s)*d(t)))-16*div(s*t,p),
              -d(d(p*K))+D*(K-k*r)+(2+Q(D,2))*H+X*d(H)-4*q*(f*g+s*t)]
        if D:rows.append(p*(d(k*r)-d(K))/2+X*H/2-2*F-p*((D+L(n)-L(l))*(d(f)*g+d(s)*t)+(D+L(l)-L(n))*(f*d(g)+s*d(t)))/D)
        return rows
    basis=[]
    for i in ([0,1,2] if A==B else [3]):
        if i==1 and j<2:continue
        for e in range(W-[1,0,0,3][i],-1,-2):
            u=[zero]*4;u[i]=(p if i==3 else one)*X**e;basis.append(u)
    at=lambda u:[v(x) for v in residual(*u) for x in range(1,W+3)]
    y=at([zero]*4)
    cols=[[a-b for a,b in zip(at(u),y)] for u in basis]
    mat=Matrix([list(row) for row in zip(*cols,[-c for c in y])])
    R,rk=mat.rref();assert rk==len(basis) and R[rk-1,rk-1]==1
    sol=tuple(sum((b[i]*R[z,rk] for z,b in enumerate(basis)),zero) for i in range(4))
    assert not any(residual(*sol))
    F,K,H,U=sol
    assert not U(1) and (not j or H(1)==4*F(1))
    return sol
@cache
def pairs(a,b):
    u,v=mode(a),mode(b);l,m=u;n,r=v
    f,k,s=linear(a);g,h,t=linear(b)
    ans={}
    for j,c in proj(u,v).items():
        ans[j,m+r]=tuple(e*c for e in radial(a[0],l,b[0],n,j))+(zero,)
    wr=p*(d(f)*g-d(g)*f+d(s)*t-d(t)*s)
    if wr:
        for j,c in proj(u,v,True).items():
            assert j>=2
            ans[j,m+r]=(zero,)*4+(4*c*wr/(L(j)*(L(j)-2)),)
    return ans
def overlap(a,b,c,d_,grad=False):
    # spherical integration by parts on the first two slots if requested
    x=proj(a,b);y=proj(c,d_)
    return sum((x[j]*y[j]*norm((j,a[1]+b[1]))*(Q(L(a[0])+L(b[0])-L(j),2) if grad else 1)
        for j in x.keys()&y.keys()),Q(0))
def weak(labels):
    ls=list(labels)
    if 'B' in ''.join(ls):
        idx=max(i for i,c in enumerate(ls) if c[0]=='B')
        ls.append(ls.pop(idx))
    assert sum(mode(a)[1] for a in ls)==0
    Y=list(map(mode,ls)); z=[linear(a) for a in ls]
    test=ls[3][0]; T,r,t=z[3]
    contact=polar=axial=zero
    for i in range(3):
        a,b=[j for j in range(3) if j!=i]
        f,k,s=z[i];g,l,u=z[a];h,m,v=z[b]
        A=overlap(Y[a],Y[b],Y[i],Y[3])
        if test=='B':
            contact+=A*(8*s*t*(l*d(h)+m*d(g)+p*(d(g)*d(h)-d(u)*d(v)))-8*u*v*p*d(s)*d(t))
            contact+=8*s*t*(g*h-u*v)*overlap(Y[a],Y[b],Y[i],Y[3],True)-8*u*v*s*t*overlap(Y[i],Y[3],Y[a],Y[b],True)
        for (j,ch),(F,K,H,U,V) in pairs(ls[a],ls[b]).items():
            if V:
                axial+=norm((j,ch))*V*proj(Y[i],Y[3],True).get(j,0)*(d(s)*t-d(t)*s+d(f)*T-d(T)*f)
                continue
            q=Q(L(Y[i][0])+L(Y[3][0])-L(j),2)
            if test=='B':
                term=p*((K-H/2)*d(s)+k*d(U))*d(t)+H*q*s*t/2
                term+=4*t*(div(s*(K-H/2)+U*k,p)+2*s*d(F)+2*U*d(f))
            else:
                term=H/2*(-p*d(k)*d(r)+4*(k*d(T)+r*d(f))+4*p*d(f)*d(T)-L(j)*k*r-4*q*f*T)
                term-=p*(K*d(k)*d(r)+k*d(K)*d(r)+r*d(K)*d(k))
                term-=4*p*(K*d(f)*d(T)+k*d(F)*d(T)+r*d(F)*d(f))
                term=-term/4
            polar+=term*norm((j,ch))*proj(Y[i],Y[3]).get(j,0)
    if test=='E':
        for i,j in combinations(range(4),2):
            a,b=[w for w in range(4) if w!=i and w!=j]
            contact-=p*d(z[i][1])*d(z[j][1])*z[a][1]*z[b][1]*A/2
    return polar,contact,axial
@cache
def tensor(t):
    # Homogenize F(z) to a Cartesian solid harmonic with r^2=uv+Z^2.
    l,m=t;F=ang(t);a=max(m,0);b=max(-m,0)
    out={}
    for i,c in enumerate(F):
        if not c:continue
        n=(l-abs(m)-i)//2
        for j in range(n+1):
            idx=(a+j,b+j,i+2*(n-j))
            out[idx]=out.get(idx,0)+c*comb(n,j)*fac(idx[0])*fac(idx[1])*fac(idx[2])
    return out
@cache
def pattern(desc):
    # Sum over the three choices per contracted index once. Group by
    # derivative multiplicities and use the off-diagonal inverse metric.
    legs=desc.split()
    names=sorted(set(''.join(legs)))
    res={}
    for vals in product(range(3),repeat=len(names)):
        sides={a:[(1-v if v<2 else v),v] for a,v in zip(names,vals)}
        spec=[]
        for word in legs:
            nums=[sides[j].pop() for j in word]
            spec.append(tuple(nums.count(z) for z in range(3)))
        spec=tuple(spec)
        res[spec]=res.get(spec,0)+2**(len(names)-vals.count(2))
    return res
@cache
def contract(desc,anglst):
    A,B,C,D=map(tensor,anglst)
    return sum((c*A[i]*B[j]*C[k]*D[l] for (i,j,k,l),c in pattern(desc).items()
              if i in A and j in B and k in C and l in D),Q(0))
@cache
def perms(kind):
    code=list(zip(kind[:4],kind[4:]))
    return [p for p in permutations(range(4)) if [code[i] for i in p]==code]
def ops(kind,labels):
    def col(desc):return sum((contract(desc,tuple(mode(labels[i]) for i in perm)) for perm in perms(kind)),Q(0))
    same=len(set(kind[:4]))==1
    if kind[4:]=='2222':
        a=col('ab ab cd cd')
        return [a] if same else [a,col('ab cd ab cd'),2*(col('ab bc cd da')-col('ab cd bc da'))]
    if kind[4:]=='2224':
        a=col('ai bi cd abcd')
        return [a] if same else [a,col('ai cd bi abcd')]
    if kind[4:]=='2233':
        return list(map(col,['ab ab ijk ijk','ab bc aij cij','ab cd abi cdi']))
    return list(map(col,['ab ijk ab ijk','ab aij bc cij','ab cij bc aij','ab abi cd cdi','ab cdi cd abi']))
def rows(kind):
    ranks=list(map(int,kind[4:]))
    for ms in product(*(range(-i,i+1) for i in ranks)):
        if sum(ms):continue
        if ms!=min(tuple(sign*ms[i] for i in p) for p in perms(kind) if kind!='EEBB2222' or p[3]==3 for sign in (-1,1)):continue
        yield [a+str(b)+str(c) for a,b,c in zip(kind,ranks,ms)]
def fit(data):
    m=Matrix(data)
    r,n=m.rref()
    assert n==m.ncols()-1 and r[n-1,n-1]==1
    vec=[r[i,n] for i in range(n)]
    for row in data:assert sum(x*y for x,y in zip(row,vec))==row[-1]
    return vec
def bridge(labels):
    b=Q(1);cnt=0
    for s in labels:
        if s[0]=='B':
            l,m=mode(s);F=ang((l,m));cnt+=1
            b*=Q(-l-1)/(2*m*F(1)) if m else Q(l+1)/d(F)(1)
    assert not cnt%2
    return b*(-1)**(cnt//2)
