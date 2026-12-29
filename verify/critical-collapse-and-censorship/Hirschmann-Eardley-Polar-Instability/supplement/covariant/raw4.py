"""Differentiate the full metric in t,r,u=cos(theta),phi. No 2+2 field equations here."""
import sympy as sp
from refine import *
import mpmath as mp
def equations(l,adm=False):
    t,r,u,ph=coord=sp.symbols('t r u ph')
    S=1-u**2
    Y=sp.legendre(l,u); Yu=Y.diff(u)
    fields=[sp.Function(k)(t,r) for k in 'ABFGabcdefij']
    A,B,F,G,a,b,d,k,h,g,i,j=fields
    bg=sp.diag(-A*B**2,A,r*r/S,r*r*S)
    pert=sp.diag(a*Y,d*Y,r*r*(k*Y/S+g*(Yu.diff(u)-u*Yu/S)),r*r*S*(k*Y-g*u*Yu))
    pert[0,1]=pert[1,0]=b*Y
    pert[1,2]=pert[2,1]=h*Yu
    inv=bg.inv(); di=-inv*pert*inv
    ix=range(4)
    def gam(metric,p,q,o):
        return (metric[q,o].diff(coord[p])+metric[p,o].diff(coord[q])-metric[p,q].diff(coord[o]))/2
    C={};H={}
    for m in ix:
        for p in ix:
            for q in ix:
                C[m,p,q]=inv[m,m]*gam(bg,p,q,m)
                H[m,p,q]=inv[m,m]*gam(pert,p,q,m)+sum(di[m,o]*gam(bg,p,q,o) for o in ix)
    res=[]
    matter=[(F,i*Y),(G,j*Y)]
    for p,q in [(0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(3,3)]:
        P,Q=coord[p],coord[q]
        ric=sum(H[m,p,q].diff(coord[m])-H[m,p,m].diff(Q)+
            sum(C[m,m,o]*H[o,p,q]+H[m,m,o]*C[o,p,q]-C[m,q,o]*H[o,p,m]-H[m,q,o]*C[o,p,m] for o in ix) for m in ix)
        res.append(ric-2*sum(f.diff(P)*v.diff(Q)+f.diff(Q)*v.diff(P) for f,v in matter))
    for f,v in matter:
        res.append(sum(di[p,q]*(f.diff(coord[p],coord[q])-sum(C[m,p,q]*f.diff(coord[m]) for m in ix))+
                inv[p,q]*(v.diff(coord[p],coord[q])-sum(C[m,p,q]*v.diff(coord[m])+H[m,p,q]*f.diff(coord[m]) for m in ix)) for p in ix for q in ix))
    args=[r];subs={u:sp.Rational(1,3)}
    for number,f in enumerate(fields):
        for ixj,ds in enumerate([(),(t,),(r,),(t,t),(t,r),(r,r)]):
            name=sp.Symbol(f'x{number}_{ixj}')
            args.append(name)
            subs[f.diff(*ds) if ds else f]=name
    res=[v.xreplace(subs) for v in res]
    if adm:
        acc=[args[1+6*k+3] for k in range(6,12)]
        mat,rhs=sp.linear_eq_to_matrix([res[i] for i in [2,4,5,6,7,8]],acc)
        return sp.lambdify(args,list(mat.inv()*rhs),'numpy',cse=True)
    return sp.lambdify(args,res,'mpmath',cse=True)
def load(n,l,num,c=9):
    data=grid(n,c,True)
    p=[arb(l.strip()) for l in open(f'fixed{n}_{c}.dat')]
    s,*v=[acb(*l.split()) for l in open(f'mode{l}_{n}_{c}_{num}.dat')]
    return data,p,s,v

def check(n,l,num,test,c=9,pre=None):
    data,p,s,v=load(n,l,num,c) if pre is None else pre
    x,y,(D,E),op=data;w=p[-1];Z=1/p[2*n+1]
    bg=arb_mat(4,n+1,p[:-1]).transpose()
    db=D*bg;ddb=E*bg
    jets=jet((op,x[:-1]),v)
    def cv(a):
        if isinstance(a,acb):return mp.mpc(cv(a.real),cv(a.imag))
        return mp.mpf(a.str(56,radius=False))
    def mul(a,b):
        u,d,e=a;v,h,g=b
        return u*v,u*h+d*v,u*g+2*d*h+e*v
    def st(a,s,r):
        v,d,e=a
        return [v,d+s*v,d/r,e+(2*s+1)*d+s*(s+1)*v,(e+s*d)/r,(e-d)/r**2]
    def pair(a,b,s,r):
        u=st(a,s,r);v=st(b,s,r)
        for t,z,q,h,sign in [(u,v,a,b,-1),(v,u,b,a,1)]:
            t[1]+=sign*w*h[0]
            t[3]+=sign*w*(2*h[1]+(2*s+1)*h[0])-w*w*q[0]
            t[4]+=sign*w*h[1]/r
        return u+v
    err=[0]*9
    for i in range(0,n,3):
        r=Z*y[i].sqrt()
        A,B,F,G=[(bg[i,j],db[i,j],ddb[i,j]) for j in range(4)]
        B=tuple(Z*u for u in B)
        m=l*(1-(c-1)*x[i]/c)
        scale=x[i]**(arb(l)/2)
        H,J,K,f,g=[mul((scale,m*scale,m*(m-2+2*m/l)*scale),jets[i][j:j+3]) for j in range(0,15,3)]
        jt=mul((r,0,0),J) # J=z/B times stored field
        jt=(jt[0],jt[1]+jt[0],jt[2]+2*jt[1]+jt[0])
        vals=[r]+st(A,0,r)+st(B,0,r)+pair(F,G,0,r)+st(mul(mul(A,H),mul(B,B)),s,r)+st(mul(A,jt),s,r)+st(mul(A,H),s,r)+st(K,s,r)+[arb(0)]*12+pair(f,g,s,r)
        result=test(*map(cv,vals))
        err=[max(e,float(abs(z))) for e,z in zip(err,result)]
        if i==0 and l==1:
            Q=[F[1],G[1]];P=[Q[0]-w*G[0],Q[1]+w*F[0]]
            V=[q-p for q,p in zip(Q,P)]
            W=[a+b*s/A[0] for a,b in zip(V,P)]
            U=[a[0]-b*K[0]/2 for a,b in zip([f,g],V)]
            print('pure gauge obstruction',l,num,abs(U[0]*W[1]-U[1]*W[0]),flush=True)
    print('max raw 4D residual',n,l,num,err,flush=True)
if __name__=='__main__':
    ctx.prec=220;mp.mp.dps=60
    for l in [2,1]:
        test=equations(l)
        for num in range(3-l):check(164,l,num,test)
