"""Exact rational local jets in (t,r,theta,phi). Direct all-lowered Riemann and fluid projections.
These are point tests. General identities of the reduction are separately checked in tov_coupled_raw.py.
"""
from flint import fmpq as Q, fmpq_series as PS, ctx
from itertools import product
from functools import lru_cache
import sympy as sp
ctx.cap=3
I=range(4)
one=PS([1])
zero=PS([0])

def radial(mode,i):
    # Units absorb 4 pi in rho and p. At r=1, freely specify a barotropic background jet.
    s=PS([0,1])
    r=one+s
    eos=Q(i+2)
    q=Q(i-3,i+4)
    if not q: q=Q(-7,3)
    a=Q(3,i+10)
    b=a/Q(i+3)
    c=Q(i+1,4*i+8)
    E=Q(5,i+7)
    f=1-2*c
    j,k,u,v=Q(i-1,4),Q(i,3),Q(1,i+1),Q(-i,7)
    B=c+b
    o=-(q/E)**2
    P=o*v+B*u
    # Solve Hamiltonian constraint for h. Rotation uses arbitrary h and h+k angular variable.
    h=((o*f-3*B)*j+(2-o-B*(3*c+b-1)/f)*k+2*(a+b)*P)/(2+3*c-a)
    if mode=='spin': h=Q(i+1,9)
    vals=[c,E,a,b,h,k,j,u,v,Q(2,i+1),Q(-1,i+2)]
    y=[PS([val]) for val in vals]
    for power in (1,2):
        c,E,rho,p,h,k,j,u,v,w,d=y
        a,b=r*r*rho,r*r*p
        f=1-2*c
        B=c+b
        N=B/f
        o=-(q*r/E)**2
        L=rho+p
        rates=[a-c,N*E,-eos*L*N,-L*N]
        if mode=='polar':
            DK=h+(N-1)*k+3*j-2*(a+b)*u
            rates.extend([DK-2*N*h-o*j,DK,(h+k-4*(a+b)*v-(1+b-a)*j)/f,
                          (eos*(h/2+o*v+B*u)+h/2+k-6*v+(a-c-3*f)*u)/f,
                          j-u+2*(N-1)*v,zero,zero])
        else:
            A=r*r*f*d*d/(6*E**2)
            G=2*r**4*L*w*w/(3*E**2)
            rates.extend([N*(A+G-2*h)+((a+b-2*c)*h-2*k+(G-A)/2)/B,
                          (1+N)*(A+G)-2*N*h,zero,zero,zero,d,(a+b)*(4*w+d)/f-3*d])
        y=[x+PS([0]*power+[(rate/r)[power-1]/power]) for x,rate in zip(y,rates)]
    return y,r,q,eos

def residual(mode,i,angle):
    y,r,q,eos=radial(mode,i)
    c,E,rho,p,h,k,j,u,v,w,d=y
    f=1-2*c
    spin=mode=='spin'
    sin,cos=angle
    sn=PS([sin,cos,-sin/2])
    Y=1-3*sn*sn/2
    # Separable terms (perturbative degree, radial jet, angular jet).
    g={(0,0):[(0,-E*E,one)],(1,1):[(0,1/f,one)],
       (2,2):[(0,r*r,one)],(3,3):[(0,r*r,sn*sn)]}
    vel=[[(0,1/E,one)],[],[],[]]
    if spin:
        g[0,3]=[(1,r*r*w,sn*sn)]
        g[0,0]+=[(2,-2*E*E*h,Y),(2,r*r*w*w,sn*sn)]
        corr=r*r*(f*d*d+4*r*r*(rho+p)*w*w)/(6*E*E)
        g[1,1].append((2,2*(corr-h)/f,Y))
        g[2,2].append((2,2*r*r*(k-h),Y))
        g[3,3].append((2,2*r*r*(k-h),sn*sn*Y))
        dp=-(rho+p)*(h+(r*w/E)**2/3)
        vel[0]+=[(2,-h/E,Y),(2,(r*w)**2/(2*E**3),sn*sn)]
        order=2
    else:
        g[0,1]=[(1,-q*r*j,Y)]
        g[0,0].append((1,-E**2*h,Y))
        g[1,1].append((1,-h/f,Y))
        g[2,2].append((1,-r*r*k,Y))
        g[3,3].append((1,-r*r*k,Y*sn*sn))
        dp=(rho+p)*((q*r/E)**2*v-h/2)
        vel[0].append((1,-h/(2*E),Y))
        vel[1].append((1,q*r*f*u/E,Y))
        vel[2].append((1,-q*v/E,PS([Y[1],2*Y[2]])))
        order=1
    def jet(items,directions):
        if 3 in directions: return zero
        t,x,z=(directions.count(l) for l in range(3))
        ans=[Q(0)]*3
        for power,R,S in items:
            rate=q if power and not spin else Q(0)
            ans[power]+=R[x]*S[z]*(rate**t if t else 1)*(2 if 2 in (x,z) else 1)
        return PS(ans)
    @lru_cache(None)
    def metric(a,b,*dd): return jet(g.get((min(a,b),max(a,b)),[]),dd)
    # Exact inverse of a diagonal matrix with one shift.
    l=3 if spin else 1
    determinant=metric(0,0)*metric(l,l)-metric(0,l)**2
    inv=[[zero for b in I] for a in I]
    for a in I: inv[a][a]=1/metric(a,a)
    inv[0][0]=metric(l,l)/determinant
    inv[l][l]=metric(0,0)/determinant
    inv[0][l]=inv[l][0]=-metric(0,l)/determinant
    pairs=[(a,b) for a,b in product(I,repeat=2) if inv[a][b]!=0]
    @lru_cache(None)
    def low(a,b,c): return (metric(a,b,c)+metric(a,c,b)-metric(b,c,a))/2
    @lru_cache(None)
    def conn(a,b,c): return sum(inv[a][m]*low(m,b,c) for m in I)
    def riem(a,b,c,d):
        return ((metric(a,d,b,c)+metric(b,c,a,d)-metric(a,c,b,d)-metric(b,d,a,c))/2
                +sum(low(m,b,c)*conn(m,a,d)-low(m,b,d)*conn(m,a,c) for m in I))
    ric=[[sum(inv[m][n]*riem(m,b,n,d) for m,n in pairs) for d in I] for b in I]
    scalar=sum(inv[m][n]*ric[m][n] for m,n in pairs)
    U=[jet(vv,[]) for vv in vel]
    Ulow=[sum(metric(a,b)*U[b] for b in I) for a in I]
    assert all((sum(U[a]*Ulow[a] for a in I)+1)[k]==0 for k in range(order+1))
    pres=[(0,p,one),(order,dp,Y)]
    dens=[(0,rho,one),(order,eos*dp,Y)]
    P=jet(pres,[])
    L=jet(dens,[])+P
    out=[]
    for a,b in product(I,repeat=2):
        G=sum(inv[a][m]*ric[m][b] for m in I)-int(a==b)*scalar/2
        out.append(G-2*(L*U[a]*Ulow[b]+P*int(a==b)))
    du=[[jet(vel[a],[b])+sum(conn(a,b,m)*U[m] for m in I) for b in I] for a in I]
    out.append(sum(U[a]*jet(dens,[a])+L*du[a][a] for a in I))
    for a in I:
        out.append(sum(L*U[b]*du[a][b]+(inv[a][b]+U[a]*U[b])*jet(pres,[b]) for b in I))
    for index,e in enumerate(out):
        for k in range(order+1):
            if spin and k==2 and index in (0,5,10,15,18): continue
            assert not e[k],(mode,index,k,e[k])
    if spin: assert out[10][2]==out[15][2]
    return [e[order] for e in out]

def identities():
    r,M=sp.symbols('r M')
    f=1-2*M/r
    w=2/M+3*M*f/(r*(2*r+3*M))
    ax=6*f*(1-M/r)/r**2
    pol=2*f*(12*r**3+12*M*r**2+18*M**2*r+9*M**3)/(r**3*(2*r+3*M)**2)
    for sign,pot in [(-1,ax),(1,pol)]:
        assert sp.cancel(w*w+sign*f*w.diff(r)-4/M**2-pot)==0
    print('PASS symbolic axial-polar intertwining, both potentials')
if __name__=='__main__':
    identities()
    for mode in ('polar','spin'):
        for i in range(1,7):
            samples=[residual(mode,i,(Q(s,l),Q(c,l))) for s,c,l in [(3,4,5),(12,5,13),(15,-8,17)]]
            assert samples[0]==samples[1]==samples[2]
            print('PASS',mode,i,'three angles, 16 mixed Einstein components, energy and Euler projections')
