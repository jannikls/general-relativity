if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
from branch import *
import sys,json,time
def save(name,hs,q):
    data=[[[[list(map(int,u)),str(v)] for u,v in (h[ij0]*w).terms().items()] for ij0 in sym] for h in hs]
    with open(name+'.json','w') as f:json.dump([data,str(q)],f,separators=(',',':'))
def read(name):
    with open(name+'.json') as f:data,q=json.load(f)
    hs=[]
    for row in data:
        h=mat()
        for (u,v),terms in zip(sym,row):
            h[u,v]=h[v,u]=sum((L(C**b*X**k*Z**l*Q(r),i,1,j,m) for (b,i,k,l,j,m),r in terms),zero)
        hs.append(h)
    return hs,Q(q)
if __name__=='__main__':
    name=sys.argv[1]
    h=seed({'A':A,'B':B,'D':A+D}[name])
    check([h])
    b,_=build([h])
    check([h,b])
    print('second OK',flush=True)
    save(name+'2',[h,b],0)
    if name!='D':
        d,q=build([h,b])
        print(q,flush=True)
        assert len(set(q.values()))==1
        q=next(iter(q.values()))
        check([h,b,d],q)
        save(name,[h,b,d],q)
        print('third OK')
