"""Recompute every claimed Bellman upper bound in integers. No optimizer on replay."""
from roots import *
import json,sys
def weights():
    w={}
    K=kernel(2000)
    for l in Path('logs/bridge256.log').read_text().splitlines():
        if not l.startswith('tensor 2000 '):continue
        _,_,i,j,h,*a=l.split()
        i,j,h=map(int,(i,j,h));k=i+j+h
        assert (i,j,h) not in w and len(a)==9
        row=[]
        for e,r in enumerate(a):
            b,c=readball(r)
            v=K[i,j,h][e]
            assert c-b==Q(1,U) and b-Q(1,U)<=v<=c
            y=c*Q(1055,1000)**k*U
            m=up(y.numerator,y.denominator)
            if h==0 and v==0:m=0 # exact finite tensor
            if h==1 and (k==1 and e<3 or k==2 and e==0):m=0
            row.append(m)
        w[i,j,h]=row
    w[0,0,0][0]=U
    assert set(w)==set(K)
    for (i,j,h),a in w.items():
        assert a==[w[j,i,h][l] for l in [0,2,1,3,5,4,6,8,7]]
        if i+j+h<=3:
            assert all(2*a[e+3]<=a[3]+a[e] for e in range(3,6))
    return w
def validate(O,N,ys):
    V=dict(zip(states(N),ys,strict=True))
    assert V[0,0,0,0,0]==U
    def F(k):
        a,s,b,t,m=k
        assert 0<=s<=a and 0<=t<=b and m%4<=b-t and m//4<=t
        if k in V:return V[k]
        j=key(a,s,b,t)
        return V[j] if j in V else O.cap(j)
    @lru_cache(None)
    def mx(k):return max(F(t)*O.q**z*1000**(3-z) for t,z in O.envelopes(k))
    cnt=0
    for s,y in V.items():
        assert type(y) is int and 0<=y<=O.cap(s)
        if y==O.cap(s):continue
        for act in O.actions(s):
            if all(sum(mx(k)*w for k,w in row)<=y*U*1000**3 for row in act):
                cnt+=1;break
        else:raise AssertionError((s,y))
    return F,cnt
def verify3():
    w=weights()
    assert w[1,1,0][0]==16573606103944
    O=Rows(w,[0,373,508,727],[0,136,307,595],1012)
    def test(w):
        return list(tail({k:[Q(v,U) for v in x] for k,x in w.items()},
                    *[[Q(x,1000) for x in v] for v in [O.p,O.h]],Q(O.q,1000)))
    ratios=test(w)
    assert max(ratios)<1
    N=18;p=Path('logs/witness.json')
    ys=json.loads(p.read_text())
    F,cnt=validate(O,N,ys)
    bad=ys.copy();bad[list(states(N)).index(key(2,0,0,0))]=0
    try:validate(O,N,bad)
    except AssertionError:pass
    else:raise RuntimeError('zero continuation accepted')
    L=Wave(O,F)
    X=calc(L);Z=root(L,X)
    W=Z(1012*U//1000);R=Z(95*U//1000)
    print('SU3 refined',cnt,len(ys),'root',show(W),'vacuum',show(R),flush=True)
    print('one slot at two choices',[F(key(0,0,1,t,t*3+1))/U for t in (0,1)])
    assert max(F(key(0,0,1,t,t*3+1)) for t in (0,1))<=95*U//1000
    def budgets(w):
        return sum(w),max(sum(y for i,y in enumerate(w) if i>>j&1) for j in range(4)),max(y for i,y in enumerate(w) if i.bit_count()==2)
    for v,caps in [(W,(470,260,120)),(R,(360,205,59))]:
        for x,m in zip(budgets(v),caps):assert 10000*x<m*U**2,(x,m)
    return dict(count=len(ys),improved=cnt,scale=U,tail=list(map(str,ratios)),pairs=list(X.values()),unrestricted=W,surviving=R)
if __name__=='__main__':print(verify3())
