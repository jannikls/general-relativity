if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from grav import *
import sympy as sp
def bgcheck():
    t,s,e1,e2,e3=sp.symbols('t s e1 e2 e3'); D=t-s; A,B,C=t-e3,t-e2,t-e1; a,b,c=e1-s,e2-s,e3-s
    g=[A*a**2*b/(C*D**3), a*A**2*B/(c*D**3), 4*A**2*B*a**2*b/D**4, c*B/(A*b), C*b/(B*a)]
    X=[t,s]; lg=[sp.log(q) for q in g]; n=5
    # Ricci of a diagonal metric g_a(t,s)
    d=lambda f,i: sp.diff(f,X[i]) if i<2 else 0
    G=lambda c_,x,y: ( (d(g[c_],y) if c_==x else 0)+(d(g[c_],x) if c_==y else 0)-(d(g[x],c_) if x==y else 0))/(2*g[c_])
    pts=[{t:sp.Rational(7,2),s:-sp.Rational(9,4),e1:1,e2:sp.Rational(1,5),e3:-1},{t:sp.Rational(17,5),s:-3,e1:2,e2:sp.Rational(1,3),e3:-sp.Rational(3,2)}]
    Gs=[[[G(c_,x,y) for y in range(5)] for x in range(5)] for c_ in range(5)]
    for x,y in [(0,0),(1,1),(2,2),(3,3),(4,4),(0,1)]:
        R=sum(d(Gs[c_][x][y],c_)-d(Gs[c_][c_][x],y) for c_ in range(5))+sum(Gs[c_][c_][f]*Gs[f][x][y]-Gs[c_][y][f]*Gs[f][c_][x] for c_ in range(5) for f in range(5))
        assert all(sp.simplify(sp.sympify(R).subs(q))==0 for q in pts),(x,y)
    print('background Ricci-flat at 2 generic rational points (all components): OK')
def flip(E,m,l,N,M,Qe,sg=1):
    """restrict to flip sector: sg=+1 tide (h^s=-h,u^s=u), sg=-1 tail (h^s=h,u^s=-u); returns dim and rank of leading (u1,u2)"""
    e3,e2,e1=E; B,ns,rk,rt=solve(E,m,l,N,M,Qe,verbose=False); nu=len(B); rng=random.Random(8); rows=[]; sN=(-1)**N; sM=(-1)**M
    ci=np.array([c for c,_,_ in B]); ii=np.array([i for _,i,_ in B]); jj=np.array([j for _,_,j in B])
    for _ in range(nu//6+30):
        t,s=rng.randrange(p),rng.randrange(p); pt=np.array([pow(t,k,p) for k in range(30)],np.int64); ps=np.array([pow(s,k,p) for k in range(30)],np.int64)
        v1=pt[ii]*ps[jj]%p; v2=ps[ii]*pt[jj]%p; q1=[np.where(ci==c,v1,0) for c in range(8)]; q2=[np.where(ci==c,v2,0) for c in range(8)]
        y1=q1[3]+q1[4]; y2=q2[3]+q2[4]; L=pow((s-e3)*(t-e1)%p,2,p); Rr=pow((t-e3)*(s-e1)%p,2,p)
        rows+=[q1[3]-sg*sN*q2[3],q1[4]-sg*sN*q2[4],q1[0]+y1+sg*sN*(q2[1]+y2),q1[2]+y1+sg*sN*(q2[2]+y2),L*q1[5]%p+sg*sM*(Rr*q2[5]%p),L*q1[6]%p+sg*sM*(Rr*q2[7]%p)]
    A=np.array(rows)%p; C=np.zeros((A.shape[0],rk),np.int64)
    for j in range(rk): 
        C[:,j]=sum((A[:,k0:k0+16]*ns[k0:k0+16,j]%p).sum(1) for k0 in range(0,nu,16))%p
    X,d=nmod_mat(C.shape[0],rk,[int(x) for x in C.ravel()],p).nullspace(); X=np.array([[int(X[i,j]) for j in range(d)] for i in range(rk)],dtype=object)
    sol=(ns.astype(object)@X)%p if d else np.zeros((nu,0))
    top=[u for u in range(nu) if ci[u] in (3,4) and ii[u]+jj[u]==N+l+4*Qe]
    r=nmod_mat(len(top),d,[int(sol[u,j]) for u in top for j in range(d)],p).rank() if d else 0
    print('E',E,'m',m,'l',l,'N',N,'M',M,'Q',Qe,'| all: dim',rk,'lead rank',rt,'|',{1:'tide',-1:'tail'}[sg],'sector: dim',d,'lead rank',r,flush=True)
    return B,sol
if __name__=='__main__':
    bgcheck()
    for E in ((-1,0,1),(0,3,10)):
        for a in ((2,2,4,8,0),(2,2,4,8,1),(2,3,6,10,0),(2,4,8,12,0),(4,4,8,12,0)):
            for sg in (1,-1): flip(E,*a,sg=sg)
    for a in ((1,1,2,6,0),(1,2,4,8,0),(1,2,4,8,1),(3,3,6,10,0)): flip((-1,0,1),*a)
