from exact import *
import sys
records={}
def log(name,A,B,step,want=None):
    c=pencil(A,B)
    N=GR+step*(len(c)-1)
    if want is not None: assert N==want,(D,name,N,want)
    print(f"D{D} {name:20s} deg={len(c)-1:2d} data={N:2d} detA={det(A)} top={c[-1]}",flush=True)
    records[str(D)+'_'+name]=dict(A=A,B=B,step=step,ratio=list(map(str,c)))
    return c

def transverse(d,r):
    m={(i,i):i+1 if i<d-1 else -(d*(d-1))//2 for i in range(d)}
    if r:
        for i,j in combinations(range(d),2):
            m[i,j]=m[j,i]=(r*i+3*j+r**2)%5-2
    return m

def transverse_basis(d):
    for i,j in combinations(range(d),2): yield sym(i,j)
    for i in range(d-1): yield {(i,i):1,(d-1,d-1):-1}

def gradient_tests():
    ct=cl=0
    for t in harmonic(d):
        V=S.v(gradient(D,D-1,t))
        assert V==predicted(S,t)
        ct+=1
    ell=frame(D,D-1)[0]
    for b in transverse_basis(d):
        W=wave(D,D-1,b)
        G=[acc((e,W)) for e in ell]
        jet(G)
        L=S.v(G)
        r=[int(i==j<D-1) for i,j in S.pairs]
        w=[(1+(i!=j))*b.get((i-1,j-1),0) for i,j in S.pairs]
        assert L==mat(S.n,lambda i,j:-12*(r[i]*w[j]-w[i]*r[j]))
        cl+=1
    print(f"D{D} full gradient basis T={ct} B={cl} verified V(T), V(B), V2=V1/2, skew, X6=0")
    assert ct==(d+2)*(d+1)*d//6-d and cl==d*(d+1)//2-1
    t=profile(d,0)
    G=gradient(D,D-1,t)
    g=gram(d,t)
    assert det(g)
    print(f"D{D} detQ={det(g)}")
    for nm,U in [('rest',S),('tilt',Tilt)]:
        V=U.v(G)
        c=log('one_'+nm,U.A,V,1,GR+2*d)
        z=Q(sum(sg(i)*x*y for i,(x,y) in enumerate(zip(U.p,ell)))**4,
            sum(sg(i)*x*x for i,x in enumerate(U.p)))
        gp=pencil(mat(d,lambda i,j:int(i==j)),g)
        assert not any(c[1::2])
        assert c[::2]==[x*(-288*z)**i for i,x in enumerate(gp)]
        assert c[2]!=-287*z*sum(g[i][i] for i in range(d))
    t=next(harmonic(d))
    log('rank_two',S.A,S.v(gradient(D,D-1,t)),1,GR+4)
    if D>=5:
        g2=sumjet(G,gradient(D,1,profile(d,1)))
        jet(g2)
        log('two_rest',S.A,S.v(g2),1)
        log('two_tilt',Tilt.A,Tilt.v(g2),1,GR+2*(S.n//2))

def sectional(K):
    out={}
    for (i,j),k in K.items():
        w=wedge(unit(D,i),unit(D,j))
        out.update(acc((k*sg(i)*sg(j),outer(w,w))))
    return out

def lovelock(K,k):
    # Generalized Kronecker delta on the complement of 0,i,j.
    def w(i,j):
        cand=[e for e in K if 0 not in e and i not in e and j not in e]
        return factorial(k)*2**(k-1)*sum(prod(K[e] for e in c)
            for c in combinations(cand,k-1) if len(set(sum(c,())))==2*(k-1))
    def entry(a,b):
        i,j=S.pairs[a]
        l,r=S.pairs[b]
        if i==j and l==r and i!=l: return w(i,l)
        if i!=j and a==b: return -2*w(i,j)
        return 0
    return mat(S.n,entry)

def controls():
    K={e:(sum(e)**2+e[0]+4)%9-3 for e in combinations(range(D),2)}
    I={e:1 for e in K}
    assert lovelock(K,1)==S.A
    for k in (2,3):
        m=prod(range(D-2*k,D-2))*k if D>=2*k+1 else 0
        assert lovelock(I,k)==[[m*x for x in r] for r in S.A]
    gb,ll=lovelock(K,2),lovelock(K,3)
    assert not zero(gb) and zero(ll)==(D<7)
    for name,p,q in [('GR',0,0),('EGB',1,0),('EH_X6',0,1),('EGB_X6',1,1)]:
        A=add(add([[10**6*x for x in r] for r in S.A],gb,p*1000),ll,q)
        log(name,A,mat(S.n,lambda i,j:0),2,GR)
    print('D',D,'X6 constant curvature factor',72 if D==7 else 0,'anisotropic X6 rank',rank(ll))
    bgs=[sectional(K),sectional(I)]
    W=wave(D,D-1,transverse(d,0))
    W2=acc((1,W),(3,wave(D,1,transverse(d,2))))
    W3=acc(*[(i,wave(D,i,transverse(d,i+1),(-1)**i)) for i in range(1,D)])
    rows=[]
    if D==5:
        special=acc((1,W),(1,wave(D,1,transverse(d,2))))
        log("Z_equal_rest",S.A,linear(S.h(special),Z(D)),2)
        log("Z_equal_tilt",Tilt.A,linear(Tilt.h(special),Z(D)),2)
    for nm,w in [('one',W),('two',W2),('many',W3)]:
        weyl(w)
        H=S.h(w)
        rows+=list(zip(*(sum(x,[]) for x in H)))
        assert all(zero(linear(H,x)) for x in (X6,T1,T2))
        B=linear(H,Z(D))
        assert rank(B)==S.n-1
        assert all(sum(r[i] for i,(a,b) in enumerate(S.pairs) if a==b)==0 for r in B)
        log('Z_'+nm,S.A,B,2,2*D*(D-2)-2)
    assert rank(rows)==3
    for W0 in bgs:
        H=S.h(W0)
        assert zero(linear(H,X6))
        rows+=list(zip(*(sum(x,[]) for x in H)))
    print('D',D,'cubic slot ranks Weyl 3, unrestricted',rank(rows))
    assert rank(rows)==7
    if D==5:
        for label,s in [('rest',S),('tilt',Tilt)]:
            v,B,F=exotic(s,W3)
            print('v primitive',v)
            assert rank(B)==1
            log('vvG_'+label,s.A,B,2,10)
            log('U_G_'+label,s.A,F,2,12)
for D in range(4,8):
    d=D-2
    GR=D*(D-3)
    S=Slice(D,unit(D,0))
    Tilt=Slice(D,(3,1,0,1)+(0,)*(D-4))
    gradient_tests()
    if D>=5: controls()
with open('pencils.json','w') as f: json.dump(records,f,sort_keys=True,separators=(',',':'))
print('PASS',len(records),'integer matrix pencils')
