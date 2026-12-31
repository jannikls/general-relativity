"""Assemble local KK fields in a fixed gauge from the prescribed rational seeds."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import json
from pathlib import Path
import taylor as t
from taylor import K,Q,Jet,inv,product,transpose,det,scale,idx
base=Path(__file__).resolve().parents[1]/'data'
a3=range(3);a6=range(6);a8=range(8)
def rat(z):return t.T(Q(str(z)))
def empty(n,m):return [[K(t.Z) for _ in range(m)] for _ in range(n)]
def nil(v):return Jet([t.Z]*10,v.b)
def tri(x,c,m,beta,branch,break_seed):
    """beta contains the physical channel weights. branch=0 uses the regular-minus-mirror combination."""
    s=1-c*c; d=x*x-1; f=x*x+3-4*c*c
    sin=s
    if m==1:
        sin=K(s.b[0].sqrt())
        for _ in range(2):sin=(sin+s/sin)/2
    P=[K(t.O)];C=[K(t.O)]
    for _ in range(6):P.append(P[-1]*x);C.append(C[-1]*c)
    w=(x-1)/(x+1);w=w*w if m==2 else w
    W={1:w,-1:1/w}
    def pol(tab,q):
        r=K(t.Z)
        for g,i,a,b,z in tab:
            if i==q and (branch==0 or g==branch):
                r+=P[a]*C[b]*W[g]*rat(z)
        return r
    def load(fn):return json.loads((base/('seed_'+fn+'.json')).read_text())
    prefix='' if m==2 else 'm1'
    gravity=load(prefix+'s2')
    if break_seed:
        row=next(row for row in gravity['up'] if row[:3]==[1,0,4])
        row[4]=str(Q(row[4])*Q(1000001,1000000))
    pref=[sin,sin,sin/d/d,sin/s/d,sin/d*t.I,sin/s/s,K(t.I)*sin/s,sin]
    z=[nil(p*(pol(gravity['up'],k)*beta[0]+pol(gravity['um'],k)*beta[1])) for k,p in enumerate(pref)]
    h=empty(3,3);h[0][0]=f/d;h[1][1]=f/s;h[2][2]=s*d
    for (i,j),v in zip([(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)],z[2:]):h[i][j]=h[j][i]=h[i][j]+v
    ep=1-6/(x+2*c+3+z[0]);em=1+2/(x-2*c-1+z[1]);v=(ep+em)/2
    G=empty(3,3);G[0][0]=K(-t.O);G[1][1]=K(t.O);G[2][2]=v
    B=empty(3,3);psi=[K(t.Z)]*5+[(ep-em)/2]
    xi=sin/((x+2*c+3)*(x-2*c-1))
    for k,j in enumerate([3,4,0,1]):
        block=load(('' if m==2 else 'm1s1')+str(k))
        def vec(i):
            return nil(xi*sum(pol(block[key],i)*beta[2+2*k+b+(14 if key.endswith('1') else 0)]
                           for key in block for b in [int(key[0]=='b')]))
        A=G if k<2 else B
        A[k%2][2]=vec(0);A[2][k%2]=A[k%2][2]*(1 if k<2 else -1);psi[j]=vec(1)
    gi=inv(G);bg=product(B,gi)
    M=empty(8,8)
    for i in a3:
        for j in a3:
            M[i][j]=gi[i][j];M[i+3][j]=M[j][i+3]=bg[i][j];M[i+3][j+3]=G[i][j]
    lp=psi[3:]+psi[:3]
    b=[sum(M[i][k]*lp[k] for k in a6) for i in a6]
    for i in a6:
        M[6][i]=M[i][6]=psi[i]/v;M[7][i]=M[i][7]=b[i]
        for j in a6:M[i][j]-=psi[i]*psi[j]/v
    M[6][6]=-1/v;M[7][7]=-v+sum(u*z for u,z in zip(lp,b))
    # Here psi.L.psi and B G^-1 B vanish to first order.
    cc=[[(0,0,1),(3,3,-1)],[(1,1,-1),(4,4,1)],[(0,1,-1),(1,0,1),(3,4,-1),(4,3,1)],
        [(0,4,-1),(1,3,1),(3,1,-1),(4,0,1)],[(2,2,1),(5,5,-1),(6,6,-1),(7,7,1)],
        [(2,6,1),(5,7,1),(6,2,-1),(7,5,-1)]]
    for j,gen in enumerate(cc):
        if m==2:
            phi=sin*(w*(x*x+4*x+5)-((x*x-4*x+5)/w if branch==0 else 0))*beta[10+j]
        else:phi=sin*w*((x+1)*(x+1)*c*beta[10+j]+(x+2)*beta[24+j])
        for a,b,u in gen:
            for i in a8:M[i][b]+=nil(phi*M[i][a])*u
    return M,h
def lift(x,c,sys,m,tide,branch,bad,coeff):
    g=[[rat(z)*(rat(sys['d'][j])/rat(sys['e'][i])).sqrt() for j,z in enumerate(row)] for i,row in enumerate(sys['H'])]
    beta=[v*(rat(a)*(39 if tide else 1)).sqrt() for v,a in zip(coeff,sys['scales'])]
    M,h=tri(x,c,m,beta,branch,bad)
    X=product(transpose(g),product(M,g))
    u=X[6][6];psi=[-X[i][6]/u for i in a6]
    A=[[X[i][j]-u*psi[i]*psi[j] for j in a6] for i in a6]
    G=inv([row[:3] for row in A[:3]])
    B=product([row[:3] for row in A[3:]],G)
    # Check the two GRS warp factors in both orientation conventions.
    f=x*x+3-4*c*c
    p4=u*det(G)
    red=A[0][0]*u
    ok=[]
    for sign in [1,-1]:
        C=c*sign;aa=f+10*(x-1+4*(1+C));bb=f+18*(x-1+4*(1-C))
        gg=(aa*f-216*(x-1+6*(1-C))*(x-1+6*(1-C)))/bb
        h1=aa+(aa-gg)*2/3;h5=aa+(aa-gg)*10/3
        dd=(65*bb-76*f+20*gg*f/aa)/9
        if (red-aa*dd/f/f).b[0].contains(0) and (p4-h5*h5/h1/h1).b[0].contains(0):ok.append(sign)
    assert ok, (red.b[0],p4.b[0])
    vol=f*(1+Jet([t.Z]*10,scale((det(h)/f/f).t,t.O/2)))
    source=product(A,[[psi[(i+3)%6].d(k) for k in [3,4,5]] for i in a6])
    F=product(source,inv(h))
    curl={}
    for a in a6:
        for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
            curl[a,i,j]=-u*vol*F[a][k];curl[a,j,i]=-curl[a,i,j]
    # Local A_phi vanishes at the point, radial components carry the wave.
    U=empty(3,3)
    for a in a3:
        for i in [0,1]:U[a][i]=Jet([t.Z]*10,scale(curl[a,i,2].t,-t.O/t.im))
        for l,(i,j) in enumerate(idx):
            if i:U[a][2].b[l]=curl[a,0,2].b[idx.index((i-1,j))]/i
            elif j:U[a][2].b[l]=curl[a,1,2].b[idx.index((0,j-1))]/j
    checks=[U[a][j].d(i+3)-U[a][i].d(j+3)-curl[a,i,j] for a in a3 for i in a3 for j in range(i+1,3)]
    frame=empty(6,6);metric=empty(6,6)
    for i in a6:frame[i][i]=K(t.O)
    for i in a3:
        for j in a3:
            frame[i][j+3]=U[i][j];metric[i][j]=G[i][j];metric[i+3][j+3]=-u*h[i][j]
    metric=product(transpose(frame),product(metric,frame))
    # Express the 3-form as exterior products of coframe rows.
    terms=[]
    for i in a3:
        for j in a3:
            for k in a3:
                if i<j:terms.append(((i,j,k+3),B[i][j].d(k+3)))
                if j<k:terms.append(((i,j+3,k+3),curl[3+i,j,k]-sum(B[i][a]*curl[a,j,k] for a in a3)))
    return metric,frame,terms,p4,checks,ok
