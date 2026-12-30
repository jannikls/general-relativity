from finite import *
from geometry import verify_graph,nb,reps
from itertools import combinations
from check import upper_exp
def geo():
    assert verify_graph()=='++++--++++------------++++--++++'
    counts=Counter()
    for v in reps:
        for i,j in combinations(nb(v),2):
            A=set(nb(i))-{v}; B=set(nb(j))-{v}
            k=len(A&B); good=sum(1 for a,b in product(A,B) if a!=b and not (set(nb(a))&set(nb(b))-{i,j}))
            assert k in (0,1) and good>=(22 if k else 18)
            counts[k,good]+=1
    return sorted((*t,v) for t,v in counts.items())
def tail(O):
    p,h,q=O.p,O.h,O.q
    assert 0==p[0]==h[0] and 0<h[1] and sorted(p)==p and sorted(h)==h
    assert all(v<=a<=1000 for a,v in zip(p,h)) and q>=1000
    ratios=[]
    for j in range(1,6):
        for e in [1,3]:
            # unoccupied, F+, F-, H
            opts=[(1000,p[5],p[5],h[5],1000)]
            for i in range(j,6):
                opts.extend([(p[i-1],q,p[i-1],p[i-1],p[i]),(p[i-1],p[i-1],q,p[i-1],p[i])])
                if i>j or e==3 or j==5:opts.append((h[i-1],p[i-1],p[i-1],q,h[i]))
            best=0
            for profile in cwr(opts,j if j<5 else 3):
                V={(0,0,0):1}
                den=U*(p if e==1 else h)[j]
                for a,b,c,d,D in profile+(opts[0],)*(2 if j==5 else 0):
                    T=Counter();den*=D
                    for (l,m,n),z in V.items():
                        T[l,m,n]+=a*z;T[l+1,m,n]+=b*z;T[l,m+1,n]+=c*z;T[l,m,n+1]+=d*z
                    V=T
                val=max(sum(w*O.w[k][E] for k,w in V.items()) for E in ([1] if e==1 else [3,4,5]))
                best=max(best,Q(val*1000,den))
            ratios.append(best)
    return ratios
def validate(O,N,ys):
    V=dict(zip(states(N),ys,strict=True))
    assert V[0,0,0,0,0]==U
    def F(k):
        a,s,b,t,m=k
        assert 0<=s<=a and 0<=t<=b and (not m or (b>t if m==1 else t>0))
        return V[k] if k in V else V.get(key(a,s,b,t),O.cap(key(a,s,b,t)))
    @lru_cache(None)
    def mx(k):return max(F(t)*O.q**z*1000**(5-z) for t,z in O.envelopes(k))
    hist=Counter()
    for s,y in V.items():
        assert type(y) is int and 0<=y<=O.cap(s)
        if y==O.cap(s):continue
        for i,act in enumerate(O.actions(s)):
            if all(sum(mx(k)*w for k,w in row)<=y*U*1000**5 for row in act):
                hist[i]+=1;break
        else:raise AssertionError((s,y))
    return F,dict(hist)
def read(b):
    B,x,N,p,h,q,ys=json.loads(Path('logs/frontier.json').read_text())
    assert B==b
    O=Rows(B,x,p,h,q)
    return O,N,ys
def run3():
    from geometry import color
    from packets import links
    from controls import char,mul,add
    from itertools import combinations
    for p,q in product(range(7),repeat=2):
        assert mul(char(3,p,q),char(3,1,0))==add(add(char(3,p+1,q),char(3,p-1,q+1)),char(3,p,q-1))
        assert mul(char(3,p,q),char(3,0,1))==add(add(char(3,p,q+1),char(3,p+1,q-1)),char(3,p-1,q))
    assert mul(char(3,1,0),char(3,1,0))==add(char(3,0,1),char(3,2,0))
    assert mul(char(3,1,0),char(3,0,1))==add(char(3,0,0),char(3,1,1))
    # Exactly four of the six incident edges are in squares, at each label.
    def paired(u,v):
        return any(x!=v and (set(nb(v))&set(nb(x)))-{u} for x in nb(u))
    for x in product(range(2),repeat=4):
        for i in range(4):
            if color(x,i)==3:
                assert sum(paired(u,v) for _,u,v,_ in links(x,i))==4
    O,N,ys=read(1150)
    B,x,*_=json.loads(Path('logs/frontier.json').read_text())
    assert (B,x,N,O.q)==(1150,1026,20,1004)
    assert O.w[2,0,0][0]==O.w[0,2,0][0]==O.w[1,0,1][0]==0<O.w[1,1,0][0]
    for (i,j,h),v in O.w.items():
        assert v==[O.w[j,i,h][k] for k in (0,2,1,3,5,4)]
    ratios=tail(O);assert max(ratios)<1
    bad=Rows(B,1050,O.p,O.h,O.q)
    assert max(tail(bad))>1
    assert tail(Rows(1200,1026,O.p,O.h,O.q))[7]>1
    print('Triality and both infinite-tail tests completed',flush=True)
    F,hist=validate(O,N,ys)
    V,_,restricted,W=O.root(F)
    K=U**2
    roots=[sum(v for i,v in enumerate(W) if i>>j&1) for j in range(6)]
    A=Q(3489,10**6);B0=Q(2942,10**6);vf=Q(3660,10**6);v=Q(87,10000)
    assert V<v*K and restricted<vf*K and (1+vf)*1000<=O.q
    assert all(c<z*K for c,z in zip(roots,[A]*4+[B0]*2))
    D=4*A+2*B0;H=max(3*A+2*B0,4*A+B0)
    T=vf+D/4+H
    assert T==Q(25518,10**6) and Q(10001,10000)*upper_exp(T)<Q(x,1000)
    assert Q(10002,10000)*(1+T+T*T/2)>Q(x,1000)
    print('All SU3 states, incident subsets, charge combinations and costs checked',len(ys),flush=True)
    return dict(geometry=geo(),tail=list(map(str,ratios)),counts=[len(ys),sum(hist.values())],
                scale=K,root=W,edges=roots,V=V,restricted=restricted,D=str(D),H=str(H),T=str(T))
if __name__=='__main__':print(run3())
