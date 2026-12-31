"""Independent coordinate and commutator controls. Work with signature +---."""
from spin import *
import mpmath as mp
def geometry(coords,metric,scalar,source,field):
    # Levi-Civita and curvature in a coordinate basis, no spin coefficients.
    dim=range(4)
    inv=metric.inv()
    def d(i,v):return s.diff(v,coords[i])
    G=[[[s.cancel(sum(inv[a,l]*(d(i,metric[j,l])+d(j,metric[i,l])-d(l,metric[i,j])) for l in dim)/2)
         for j in dim] for i in dim] for a in dim]
    def R(a,b,i,j):
        return d(i,G[a][j][b])-d(j,G[a][i][b])+sum(G[a][i][l]*G[l][j][b]-G[a][j][l]*G[l][i][b] for l in dim)
    def lower(a,b,i,j):return s.simplify(sum(metric[a,l]*R(l,b,i,j) for l in dim))
    for i,j in product(dim,repeat=2):
        assert s.simplify(s.trigsimp(sum(R(l,i,l,j) for l in dim)))==0
    print('Ricci all 16 entries zero')
    def wave(f):return s.simplify(sum(inv[i,j]*(d(i,d(j,f))-sum(G[l][i][j]*d(l,f) for l in dim)) for i,j in product(dim,repeat=2)))
    eq('curved zeroth equation',wave(scalar)+source*scalar)
    def maxwell(F):
        upper=inv*F*inv
        return [s.simplify(d(i,F[j,l])+d(j,F[l,i])+d(l,F[i,j])) for i,j,l in combinations(dim,3)]+[
            s.simplify(sum(d(i,upper[i,j])+sum(G[i][i][l]*upper[l,j]+G[j][i][l]*upper[i,l] for l in dim) for i in dim)) for j in dim]
    assert maxwell(field)==[0]*8
    print('all dF and divergence components zero')
    return lower,wave,maxwell
T,R,H0,phi,mass=sy('T R theta phi mass',positive=True)
fun=1-2*mass/R
fr=s.zeros(4);fr[0,1]=1/R**2;fr[1,0]=-fr[0,1]
print('Schwarzschild')
D,box,Max=geometry([T,R,H0,phi],s.diag(fun,-1/fun,-R*R,-R*R*s.sin(H0)**2),1/R,-2*mass/R**3,fr)
eq('D tidal radial',D(0,1,0,1),2*mass/R**3)
eq('D tidal angular',D(0,2,0,2)/(fun*R**2),-mass/R**3)
eq('D tidal angular 2',s.trigsimp(D(0,3,0,3)/(fun*R**2*s.sin(H0)**2)),-mass/R**3)
reject('Coulomb power minus one',Max(R*fr)[4])
reject('free curved wave on 1/R',box(1/R))
print('pp wave')
u,v,x,y=sy('u v x y',real=True)
wave=s.zeros(4);wave[0,0]=x**3-3*x*y**2
wave[0,1]=wave[1,0]=1;wave[2,2]=wave[3,3]=-1
pol=s.zeros(4);pol[0,2]=1;pol[0,3]=s.I
pol=pol-pol.T
N1,box,Max=geometry([u,v,x,y],wave,1/(x+s.I*y),0,pol)
for a,b0 in product([2,3],repeat=2):
    eq('N real tidal '+str((a,b0)),N1(0,a,0,b0),-3*s.re((x+s.I*y)*pol[0,a]*pol[0,b0]))
reject('N wrong multiplier',Max(x*pol)[2])
reject('N wrong scalar',box(1/(x*x+y*y)))
# Check the one-sided Schwarzschild derivative with generated weighted brackets.
t0,pa,pu,eu,va,aa=sy('t0 pa pu eu v a')
bg={**adapt,rb:r,m:t0,mb:t0,t:0,B:0,A:0,C:0,S:0,Sb:0,N:0,Nb:0,W:0,Wb:0,Y:X}
def bc(i,j,I,J,F,grad):return bracket(i,j,I,J,F,grad).subs(bg)
gA=[pa,sy('ea'),u,va-t0*aa]
EA=pu-bc(p,E,2,0,aa,gA)-r*u
EB=eu-bc(e,E,2,0,aa,gA)
eq('E(pa-ra)',EA,pu-2*r*u)
reject('printed EA',EA-(pu-r*u))
eq('E(ea)',EB,eu-2*(r*t0+X)*aa)
Epu=-bc(p,E,1,1,u,[pu,eu,0,0])
Eeu=-bc(e,E,1,1,u,[pu,eu,0,0])
E2A=deriv(EA,{pu:Epu,aa:u})
E2B=deriv(EB,{eu:Eeu,aa:u})
eq('one-sided angular curl',va*E2A-u*E2B-3*X*u*u,(2*r*t0-X)*u*u)
PA=r*va-(r*t0-X)*aa-t0*pa-bc(p,P,2,0,aa,gA)-(r*t0-X)*aa-r*gA[3]
eq('PA after u=0',PA,-t0*(pa-r*aa)+(4*X-2*r*t0)*aa)
ptab={X:3*t0*X,r:r*t0-X,t0:t0*t0,va:t0*va,aa:va-t0*aa}
K=2*r*t0-X
first=2*K*va+3*X*t0*aa
eq('one-sided radial contradiction',deriv(first,ptab)-3*t0*first,-3*X*t0*va)
# Force evaluation independently using high precision numerical differentiation.
for prec in (80,150):
    mp.mp.dps=prec
    for j in range(1,17):
        R0=mp.mpf(12+j)/5
        F=lambda R:1-2/R
        lap=lambda f:-mp.diff(lambda z:z**2*F(z)*mp.diff(f,z),R0)/R0**2
        residual=lap(lambda r:1/r)-2/R0**4
        wrong=lap(lambda r:1/r)+2/R0**4
        assert abs(residual)<mp.eps*100 and abs(wrong)>mp.mpf('1e-4')
        z0=mp.mpc(j,2)/9
        wave2=lambda g:mp.diff(lambda v:g(z0+v),0,2)+mp.diff(lambda v:g(z0+mp.j*v),0,2)
        assert abs(wave2(lambda z:1/z))<mp.eps*1000
        assert abs(wave2(lambda z:1/abs(z)**2))>mp.mpf('0.01')
    print(prec,'decimal digits, 32 direct scalar tests and 32 false variants separated')
print('CONTROLS PASS')
