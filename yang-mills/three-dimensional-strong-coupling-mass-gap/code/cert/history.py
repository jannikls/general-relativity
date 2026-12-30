"""Rebuild the history graph geometrically with tuple suffixes and no ternary encoding."""
from joint import distances
from geometry import *
import numpy as np
from pathlib import Path
def run():
    adj,change,dist,centers={},{},{},{}
    for v in reps:
        u=(v[0],v[1])
        centers[v]={x:i for i,x in enumerate(distances(u,6))}
    for v in reps:
        assert centers[v][v]==0
        adj[v]=[centers[v][a] for a in nb(v)]
        for t in nb(v):
            dx=tuple(x-x%2 for x in t[0])
            r=(tuple(x%2 for x in t[0]),t[1])
            arr=[]
            for x,i in centers[v]:
                z=tuple(a-b for a,b in zip(x,dx)),i
                arr.append((centers[r].get(z,-1),distances(r,6).get(z,99)))
            change[v,centers[v][t]]=r,arr
    ids={};S=[];T=[]
    def add(v,w):
        k=v,w
        if k not in ids:ids[k]=len(S);S.append(k)
        return ids[k]
    for v in reps:
        for i in adj[v]:add(v,(i,))
    for v,w in S:
        for i in adj[v]:
            if i==w[0]:continue
            u,arr=change[v,i]
            a=[arr[0][0]];r=0
            for age,x in enumerate(w,2):
                k,d=arr[x]
                if age+d>12:break
                r+=int(k==0)
                if age<12:a.append(k)
            T.append(4*add(u,tuple(a))+r)
    assert len(S)==327904
    t=np.asarray(T,dtype=np.int64).reshape(-1,3)
    weights=np.array([3000,2180,1635,1308],dtype=np.int64)[t%4]
    f=np.full(len(S),10**12,dtype=np.int64)
    rows=Path('logs/returns256.log').read_text().splitlines()
    for j in range(1,51):
        g=((weights*f[t//4]).sum(axis=1)+8999)//9000
        assert 'bound %d %d'%(j,max(g.tolist())) in rows
        if j==50:
            q=max((100000000*int(y)+int(x)-1)//int(x) for x,y in zip(f,g))
            assert 'perron %d %d %d'%(q,f.min(),f.max()) in rows
        f=g
    print('Independent return-memory reconstruction OK')
if __name__=='__main__':run()
