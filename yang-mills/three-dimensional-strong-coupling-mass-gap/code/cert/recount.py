"""Recount all 576 neutral entries with exact, variable-size odd-label sets."""
from packets import *
def recount():
    _,W,_,w=inputs()
    assert w==[0,0,0,2,1,10,58,228,1217,6070,30766,156704,814095,4221644]
    for v in reps:
        vertices={};adj=[];bits={};rev=[]
        def num(t):
            if t not in vertices:
                vertices[t]=len(adj);rev.append(t);adj.append(None)
            return vertices[t]
        def edges(j):
            if adj[j] is None:
                a=rev[j]
                adj[j]=[(num(c if b==a else b),bits.setdefault(d,1<<len(bits))) for _,b,c,d in links(*a)]
            return adj[j]
        num(v)
        bucket=[{} for _ in range(14)]
        totals=[[0]*4 for _ in range(14)]
        def dfs(y,x,s,i,n):
            key=(s<<15)+y
            value=bucket[n].get(key)
            if value is None:bucket[n][key]=4*x+i
            else:
                z=4*x+i
                if type(value)==int:value=[value];bucket[n][key]=value
                for t in value:
                    if t//4!=x and t%4!=i:
                        totals[n][t%4]+=1
                        totals[n][i]+=1
                value.append(z)
            if n<13:
                for a,d in edges(y):
                    if a!=x:dfs(a,y,s^d,i,n+1)
        for i,(y,s) in enumerate(edges(0)):dfs(y,0,s,i,1)
        assert len(adj)<32768
        for n in range(2,14):assert totals[n]==[W[*arc(v,t),2*n] for t in nb(v)]
        print('exact',v,totals[13],flush=True)
        del bucket
if __name__=='__main__':recount()
