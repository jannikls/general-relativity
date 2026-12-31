"""Recheck the legacy families with exact decimal input, new profile verifier and closed cell tests."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
from flint import arb as A, fmpq as Q,ctx
from fractions import Fraction
from pathlib import Path
from itertools import groupby
import json,flint,time,socket
ctx.threads=1
def r(a,b=1):return A(Q(a,b))
def dec(s):
    f=Fraction(s)
    return r(f.numerator,f.denominator)
families=['0.1','0.15','0.2','0.25','0.305','0.5']
def load(tag):
    data=json.loads(Path('weights/legacy/fam'+tag+'.json').read_text(),parse_float=str)
    assert tag==data['j']
    j=dec(tag);grid=list(map(dec,data['S']))
    assert grid[0]==0 and all(a<b for a,b in zip(grid,grid[1:]))
    X=[int(Fraction(t)*1000) for t in data['x']]
    assert all(Fraction(t)==Fraction(x,1000) for t,x in zip(data['x'],X))
    assert X[:2]==[0,300] and X[-1]==30000 and all(a<b for a,b in zip(X,X[1:]))
    X=[i*1000 for i in X[1:]]
    weights=data['w'];assert len(grid)==len(weights)==18
    heights=[];slopes=[];kernels=[];targets=[]
    for row in weights:
        p=list(map(dec,row['p']))
        assert p[0]==0 and min(p)>=0 and len(p)==len(X)
        p=p[1:]
        H=[r(1,5000)];K=[]
        for i in reversed(range(len(p))):
            a=p[i]
            w=a-2*j*j*a*a/(1+8*j*j*H[-1])
            assert w>=0
            K.append((2*w).sqrt())
            H.append(H[-1]+a*r(X[i+1],X[i]).log())
        heights.append(H[::-1]);kernels.append(K[::-1]);slopes.append(p)
        targets.append(dec(row['s']))
    assert min(targets)>0
    # At fixed interpolation, shear positivity is convex in the triplet (h,h_t,p).
    # In lambda, h,h_t,p are all affine, so endpoints suffice too.
    for i in range(17):
        for k in (i,i+1):
            for t,h in enumerate(heights[k]):
                ht=grid[k]*(heights[i][t]-heights[i+1][t])/(grid[i+1]-grid[i])
                p=max(slopes[k][max(0,t-1):t+1])
                assert 2*h-ht>0 and p*p<16*(2*h-ht)*(h/2+1/(16*j*j)),(tag,i,k,t)
    pi4=A.pi()/4
    def margins(F,t,tail=False):
        f=r(F,10**6)
        def prim(y):
            if y==F:return f*pi4
            z=r(y,F)
            return f*(z*(1-z*z).sqrt()+z.asin())/2
        knots=[u for u in X if u<t]+[t]
        vals=list(map(prim,knots))
        I=[v-u for u,v in zip(vals,vals[1:])]
        base=A(0) if tail else 1/f
        return [base+sum((x*y for x,y in zip(K,I)),A(0))-s*(1+S/(2*f*f)).sqrt()
                for K,s,S in zip(kernels,targets,grid[1:]+[grid[-1]])]
    end=X[-1];assert min(margins(end,end,True))>0
    stack=[(X[0],end)]
    count=0
    while stack:
        a,b=stack.pop()
        if all(y>0 for y in margins(a,a)+margins(b,a)):
            count+=1
        else:
            assert b-a>=2,(tag,a,b)
            m=(a+b)//2
            stack.extend([(a,m),(m,b)])
    print('legacy j<=',tag,'18 profiles, 17 shear transitions, equator boxes',count,flush=True)
    return grid,targets,[H[0] for H in heights]
def price(f,a,b,J,N,t):
    assert N>0 and t>0 and t<A.pi()
    g=(t-t.sin()*t.cos())/t.sin()**2
    H=(t/t.sin())**2-1
    assert H>0 and 8*J<N*t+4*a*g
    S=2*b*g**2/H
    G,T,Y=f
    assert 0<S<G[-1]
    result=A(0)
    for i,(l,h) in enumerate(zip(G,G[1:])):
        last=S<h
        assert last or S>h
        x=S if last else h
        ds=(T[i+1]-T[i])/(h-l);dh=(Y[i+1]-Y[i])/(h-l)
        # Bernstein coefficients of positive constant minus s²(N+S) on each subinterval
        for w in range(8):
            left=l+(x-l)*w/8;right=l+(x-l)*(w+1)/8
            L=T[i]+ds*(left-l);R=T[i]+ds*(right-l)
            u=N+left;v=N+right
            assert L*L*u<2 and R*R*v<2 and L*L*v+2*L*R*u<6 and R*R*u+2*L*R*v<6
        s=T[i]-l*ds;y=Y[i]-l*dh
        def primitive(u):return 2*((s*s-2*y)*u**3/3+(2*s*ds-2*dh)*S*u**5/5+ds*ds*S*S*u**7/7)
        result+=primitive(A(1) if last else (h/S).sqrt())-primitive((l/S).sqrt())
        assert result.is_finite(),(a,b,i,l,S,s,y,ds,dh,primitive(A(1) if last else (h/S).sqrt()),primitive((l/S).sqrt()))
        if last:return result
    raise AssertionError
def verify():
    packs=list(map(load,families))
    lines=[list(map(int,l.split())) for l in Path('weights/witness.txt').read_text().splitlines()]
    end=0;cells=0;steps=0
    def sub(a,b,u,v,c,n=0):
        nonlocal steps
        steps+=1
        disc=a*a+4*u*u
        if disc>1:return
        gap=(1-disc.sqrt())**2/4
        k=(1+a)*c+c*c*u*u
        q=k>r(565,1000) or gap<(1-r(565,1000))*u*u
        m2=((1+a)/2)**2
        s=(1-k)*v*v<(1-r(941,1000)**2)*(m2+v*v) or gap<(1-r(941,1000)**2)*(m2+u*u)
        if q and s:return
        assert n<30,(a,b,u,v,c)
        if b-a>v-u:
            mid=(a+b)/2
            sub(a,mid,u,v,c,n+1);sub(mid,b,u,v,c,n+1)
        else:
            mid=(u+v)/2
            sub(a,b,u,mid,c,n+1);sub(a,b,mid,v,c,n+1)
    for (lo,hi),block in groupby(lines,lambda w:tuple(w[:2])):
        assert lo==end and hi>lo
        end=hi;cells+=1
        a,b=r(lo,10000),r(hi,10000);u=A(0)
        for _,_,i,J,N,t in block:
            v=r(J,10**6)
            assert 0<=i<6 and Q(J,10**6)<=Q(int(Fraction(families[i])*1000),1000) and v>u
            c=price(packs[i],a,b,v,r(N,100),r(t,10**6))
            sub(a,b,u,v,c)
            u=v
        assert a*a+4*u*u>=1 and c>r(328,1000),(a,u,c,a*a+4*u*u)
        print('strip',lo,hi,'full spin c',c.str(12))
    assert end==10000 and cells==106
    print('charge strips',cells,'spin witnesses',len(lines),'subdivision nodes',steps)
print('Host',"worker",'FLINT',flint.__FLINT_VERSION__,'python-flint',flint.__version__)
for bits in [256,512]:
    ctx.prec=bits;t=time.monotonic()
    verify()
    print('LEGACY PASS',bits,'seconds %.3f'%(time.monotonic()-t),flush=True)
