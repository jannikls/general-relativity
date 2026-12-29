"""Fix c=2, choose real s and solve for real double roots near the cusp."""
if not __debug__: raise RuntimeError("no optimization")
from certify import *
import csv
def arm(s,f,initial):
    def system(v,N):
        L,x,b,T=v
        F,D,G=jets([s,L,x,b,T,C(0)],f,N)
        idx=(0,1,3,4)
        return Mat([[F[i,0]] for i in idx]),Mat([[D[i,j] for j in (1,2,3,4)] for i in idx]),G
    X=initial
    for N in (120,135,150,180,210):
        F,A,_=system(X,N)
        delta=A.solve(F)
        X=[(v-delta[i,0]).mid() for i,v in enumerate(X)]
    box,D,[G]=inclusion(X,lambda v:system(v,240),R('1e-27'),True)
    assert D[2,0].abs_lower()>0
    curv=G[0][2]-D[0,0]*G[1][2]/D[2,0]
    assert curv.abs_lower()>0
    return box,curv.real

def branches():
    with open('arms.csv','w') as stream:
        writer=csv.writer(stream)
        writer.writerow(['f','ds','s','x','b','L','quadratic'])
        for f in [R(1),half]:
            s,L,x,b,T,U=refine(f)
            roots=[]
            for j in (-8,-4,-2,-1,1,2,4,8):
                h=R(j)/1024
                v=(s+h).mid()
                (l,y,B,t),q=arm(v,f,[L+T*h+U*h*h,x,b,T+2*U*h])
                assert q*j>0
                assert all(not y.overlaps(k) or not B.overlaps(g) for k,g in roots)
                roots.append((y,B))
                writer.writerow([a.mid().str(22,radius=False) for a in (f,h,v.real,y.real,B.real,l.real,q)])
if __name__=='__main__':branches()
