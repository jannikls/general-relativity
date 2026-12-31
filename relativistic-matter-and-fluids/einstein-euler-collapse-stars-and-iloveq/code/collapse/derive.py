"""Generate separated four-dimensional equations by differentiating the metric."""
import sympy as s
from pathlib import Path
if not __debug__: raise RuntimeError("No optimized mode")
T,r,th,ph=s.symbols('T r theta phi',positive=True)
x=r/T
lam,k=s.symbols('lambda k')
I=range(4)
def D(f,i):return -f.diff(T) if i==0 else f.diff((T,r,th,ph)[i])
def field(name):return s.Function(name)(x)
def tensor(l):
    al,a,v,d=map(field,['alpha','a','v','d'])
    w=1/s.sqrt(1-v*v)
    u=s.Matrix([w/al,w*v/a,0,0])
    rho=d/T**2
    sn=s.sin(th)
    g=s.diag(-al**2,a**2,r*r,r*r*sn**2)
    gi=s.diag(*[1/g[i,i] for i in I])
    f=T**(-lam)
    Y=(3*s.cos(th)**2-1)/2 if l else s.S.One
    y=Y.diff(th)
    H=s.zeros(4)
    H[0,0]=f*Y*field('h00')
    H[1,1]=f*Y*field('h11')
    if l:
        H[0,1]=H[1,0]=f*Y*field('h01')
        H[2,2]=f*Y*r*r*field('K')
        H[3,3]=sn**2*H[2,2]
        for i in range(2):
            H[i,3]=H[3,i]=r*f*sn*y*field('odd'+str(i))
    drho=f*Y*field('D')/T**2
    du=s.Matrix([0,f*Y*field('U'),f*y*field('V')/r,f*y*field('W')/(r*sn)])
    du[0]=-(2*(u.T*g*du)[0]+(u.T*H*u)[0])/(2*(g*u)[0])
    assert s.cancel(2*(u.T*g*du)[0]+(u.T*H*u)[0])==0
    dg=-gi*H*gi
    def conn(b):
        return {(i,j,m):(D(b[i,j],m)+D(b[i,m],j)-D(b[j,m],i))/2 for i in I for j in I for m in I}
    C,E=conn(g),conn(H)
    G={(i,j,m):gi[i,i]*C[i,j,m] for i,j,m in C}
    A={(i,j,m):gi[i,i]*E[i,j,m]+sum(dg[i,q]*C[q,j,m] for q in I) for i,j,m in C}
    def prod(B,F,i,j):
        return sum(B[m,i,j]*F[q,m,q]-B[m,i,q]*F[q,j,m] for m in I for q in I)
    def div(B,i,j):return sum(D(B[m,i,j],m)-D(B[m,i,m],j) for m in I)
    R=s.Matrix(4,4,lambda i,j:div(G,i,j)+prod(G,G,i,j))
    if not l:
        Ein=R-g*(gi*R).trace()/2
        # Compare with mass, lapse and flux equations before dividing by density
        assert s.cancel(Ein[0,0]-al**2*((1-a**-2)/r**2+2*D(a,1)/r/a**3))==0
        assert s.cancel(Ein[1,1]-((1-a*a)/r**2+2*D(al,1)/r/al))==0
        assert s.cancel(Ein[0,1]-2*D(a,0)/r/a)==0
    W=g*u
    B=H*u+g*du
    M=(1+k)*W*W.T+(1-k)*g/2
    N=(1+k)*(W*B.T+B*W.T)+(1-k)*H/2
    eq={}
    for i in I:
        for j in range(i,4):
            q=div(A,i,j)+prod(A,G,i,j)+prod(G,A,i,j)-8*s.pi*(drho*M[i,j]+rho*N[i,j])
            if q!=0:eq['E'+str(i)+str(j)]=q
    # Redundant fluid equations allow direct identification of acoustic characteristics
    t=rho*((1+k)*u*u.T+k*gi)
    b=drho*((1+k)*u*u.T+k*gi)+rho*((1+k)*(u*du.T+du*u.T)+k*dg)
    for i in I:
        q=sum(D(b[j,i],j)+sum(A[j,j,m]*t[m,i]+G[j,j,m]*b[m,i]+A[i,j,m]*t[j,m]+G[i,j,m]*b[j,m] for m in I) for j in I)
        if q!=0:eq['C'+str(i)]=q
    # cos^2=1/2 is a nonzero sample of scalar, vector and tracefree tensor harmonics
    var=s.Symbol('x',positive=True)
    names=['alpha','a','d','v','h00','h11','h01','K','odd0','odd1','D','U','V','W']
    def ode(q):
        q=q.subs({th:s.pi/4,T:1}).subs(r,var).doit()
        sub={}
        for name in names:
            h=s.Function(name)(var)
            for n in range(3):sub[h.diff(var,n)]=s.Symbol(name+'_' + str(n))
        q=q.xreplace(sub)
        assert not q.has(s.Derivative,s.Subs,T,th,r)
        return q
    values=[ode(v) for v in eq.values()]
    pairs,res=s.cse(values,s.numbered_symbols('tmp'))
    lines=['# Evaluate in order. All E and C rows vanish. See the angular perturbation equations in the monograph.']
    lines += [str(a)+' = '+str(b) for a,b in pairs]
    lines += [a+' = '+str(b) for a,b in zip(eq,res)]
    Path('ell'+str(l)+'.txt').write_text('\n'.join(lines)+'\n')
    print('4D perturbation rows ell',l,list(eq),len(pairs),'common expressions')
if __name__=='__main__':
    tensor(0)
    tensor(2)
