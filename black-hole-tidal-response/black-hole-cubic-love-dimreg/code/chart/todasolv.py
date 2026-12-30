"""Solvability of  Lap v + (p e^v)_xx = 2 in polynomials, arbitrary order, multilinear in given legs v1=P_l'(x)Y_lm.
 order-k obstruction for multipole l:  int_{-1}^1 p P_l' <G_k>_l dx, G_k = [e^v - v]_k ; must vanish."""
import sys,itertools,random
from core import *
def run(legs,ctrl=0):
    n=len(legs);full=(1<<n)-1
    V={}   # mask -> {(a,b,e): poly}
    def mulF(f,g):
        r={}
        for (a,b,e),v in f.items():
            for (c,d,h),w in g.items():
                x=v*w
                if e+h<2: k=(a+c,b+d,e+h);r[k]=r.get(k,Z)+x
                else:
                    k=(a+c,b+d,0);r[k]=r.get(k,Z)+x
                    k=(a+c+1,b+d+1,0);r[k]=r.get(k,Z)-x
        return {k:v for k,v in r.items() if v!=0}
    def addF(f,g):
        r=dict(f)
        for k,v in g.items():
            t=r.get(k,Z)+v
            if t==0: r.pop(k,None)
            else: r[k]=t
        return r
    def harmF(f):
        out={};cur=dict(f)
        if not f: return out
        for l in range(max(sum(k) for k in f),-1,-1):
            top={k:v for k,v in cur.items() if sum(k)==l}
            if not top: continue
            acc=dict(top);lev=top;dg=l
            while dg>=2:
                nx={}
                for (a,b,e),v in lev.items():
                    if a and b: nx[a-1,b-1,e]=nx.get((a-1,b-1,e),Z)-v*4*a*b/fmpq(l*(l+1)-(dg-2)*(dg-1))
                acc=addF(acc,nx);lev=nx;dg-=2
            out[l]=acc;cur=addF(cur,{k:-v for k,v in acc.items()})
        return out
    EX={0:{(0,0,0):fmpq_poly([1])}}  # e^v multilinear
    obs=[]
    for size in range(1,n+1):
        for mk in range(1,full+1):
            if bin(mk).count('1')!=size: continue
            subs=[q for q in range(1,mk) if q&mk==q]
            if size==1:
                i=mk.bit_length()-1;l,m=legs[i];d=D(Leg(l))
                V[mk]={k:d*v for k,v in Yh(l,m).items()};EX[mk]=dict(V[mk]);continue
            # e^v|_mk = v_mk + G ; use  E' = v' E  recursion on lowest bit: E_mk = sum_{q containing low} v_q E_{mk-q}
            low=mk&-mk;G={}
            for q in subs:
                if q&low: G=addF(G,mulF(V[q],EX[mk^q]))
            sol={}
            for l,g in harmF(G).items():
                for k,poly in g.items():
                    src=-(D(D(P*poly)))      # (p u)'' - L u = src
                    lam=LL(l)
                    # polynomial solve; p u=q
                    u=Z;res=src;N=src.degree()
                    if src!=0:
                        for dg in range(N,-1,-1):
                            c=res[dg] if dg<=res.degree() else fmpq(0)
                            den=fmpq((dg+2)*(dg+1)-lam)
                            if den==0:
                                obs.append((size,l,c==0));continue
                            mon=fmpq_poly([0]*dg+[1])*(c/den);u=u+mon;res=res-(D(D(P*mon))-mon*lam)
                        assert res==0 or not obs[-1][2]
                    if u!=0: sol[k]=sol.get(k,Z)+u
            V[mk]=sol;EX[mk]=addF(G,sol)
            if ctrl and size==2: EX[mk]=addF(EX[mk],{k:v*fmpq(ctrl) for k,v in mulF(V[low],V[mk^low]).items()})  # control: e^v -> e^v + ctrl v^2/2... breaks integrability
    return obs
if __name__=='__main__':
    tests=[[(2,1),(2,-1),(2,2)],[(3,3),(3,-1),(3,-2)],[(2,2),(2,0),(4,-3)],[(2,1),(3,2),(3,-3)],[(2,2),(2,-1),(2,1),(2,-2)],[(2,2),(3,-1),(2,1),(3,-3)],[(2,2),(2,-1),(2,1),(2,-2),(2,1)],[(2,1),(3,-1),(2,1),(2,-2),(3,2)]]
    random.seed(1)
    for _ in range(int(sys.argv[1]) if len(sys.argv)>1 else 60):
        ls=[random.randint(1,6) for _ in range(3)];tests.append([(l,random.randint(-l,l)) for l in ls])
    bad=0;res=0
    for t in tests:
        o=run(t);b=[x for x in o if not x[2]];bad+=len(b);res+=len(o)
        if len(t)>3 or b: print(t,'resonances met',len(o),'by order',{k:sum(x[0]==k for x in o) for k in range(2,7)},'OBSTRUCTED' if b else 'all solvable',flush=True)
    print('tests',len(tests),'resonances',res,'violations',bad)
    c=0;cn=0
    for t in tests[8:30]:
        o=run(t,ctrl=fmpq(1,7));cn+=1;c+=any(not x[2] for x in o)
    print('control (deformed nonlinearity): obstructed',c,'of',cn)
