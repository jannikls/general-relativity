"""From the metric and stress tensor, with no imported expressions."""
import sympy as s
sy=s.symbols
t,r,o,f=sy('t r theta phi',positive=True)
coords=t,r,o,f
I=range(4)
al,a,v,rho,p=[s.Function(q)(t,r) for q in ['alpha','a','v','rho','p']]
pi=s.pi
metric=s.diag(-al**2,a**2,r*r,r*r*s.sin(o)**2)
inv=metric.inv()
def check(q):
    h=s.factor(s.cancel(q))
    assert h==0,h
G=[[[sum(inv[i,l]*(metric[l,j].diff(coords[k])+metric[l,k].diff(coords[j])-metric[j,k].diff(coords[l]))/2 for l in I) for k in I]for j in I] for i in I]
def Ric(i,j):
    return s.trigsimp(sum(G[h][i][j].diff(coords[h])-G[h][i][h].diff(coords[j])+sum(G[h][h][l]*G[l][i][j]-G[h][j][l]*G[l][i][h] for l in I) for h in I))
Ricci=s.Matrix(4,4,Ric)
Ein=Ricci-metric*(inv*Ricci).trace()/2
u=s.Matrix([1/al,v/a,0,0])/s.sqrt(1-v*v)
normal=s.Matrix([v/al,1/a,0,0])/s.sqrt(1-v*v)
T=(rho+p)*u*u.T+p*inv
res=inv*(Ein-8*pi*metric*T*metric)
L,H,J,Z,w,k,c,x,lam=sy('L H J Z w k c x lam')
g=1+k
sub={a.diff(r):a*L/r,al.diff(r):al*H/r,a.diff(t):x*a*J/r,p:k*rho,rho:w/(4*pi*r*r*a*a),x:Z*al/a}
ell,hh,jj=[s.factor(s.solve(q.subs(sub,simultaneous=True).subs(p,k*rho).subs(rho,w/(4*pi*r*r*a*a)).subs(x,Z*al/a),b)[0]) for q,b in zip([res[0,0],res[1,1],res[1,0]],[L,H,J])]
print('L,H,J',ell,hh,jj)
Ac=1+2*(ell.subs(a,1)-jj)
check(ell.subs(a,s.sqrt(Ac))-jj)
hc=hh.subs(a,s.sqrt(Ac))
check(hc-w*g*(1+v**2+v/Z)/(1-v**2))
div=s.Matrix([sum(T[j,i].diff(coords[j])+sum(G[j][j][b]*T[b,i]+G[i][j][b]*T[j,b] for b in I) for j in I) for i in I])
energy,force=[s.cancel((V.T*metric*div)[0]*a*r*s.sqrt(1-v*v)) for V in [-u,normal]]
P,Q,U,V=sy('P Q U V')
fluid={a.diff(t):x*a*J/r,al.diff(r):al*H/r,v.diff(r):(1-v*v)*P/r,v.diff(t):(1-v*v)*x*(P+V)/r,rho.diff(r):rho*(Q-2*L-2)/r,rho.diff(t):rho*x*(Q+U-2*J)/r}
en,mo=[s.factor(z.subs(p,k*rho).doit().subs(fluid).subs(x,Z*al/a)/rho) for z in [energy,force]]
print('energy, normal',en,mo)
def char(b):
    h=s.expand((mo+b*en).subs(k,c**2)/(1+c**2))
    d=s.factor(h.diff(P))
    F=s.factor(-(h-d*(P+b*Q/(1+c**2))))
    check(d-Z*(1+b*v)-v-b)
    check(F-(-(1+b*v)*H-(v+b)*Z*J-2*b*v+2*b/(1+c*c)*(d*L+v+b)-Z*(1+b*v)*(V+b/(1+c*c)*(U-2*(J-L)))))
    return d,F
def bg(b):
    d,F=char(b)
    return d,s.factor(F.subs({U:0,V:0,J:jj,L:jj,H:hc}).subs(k,c*c))
dp,fp=bg(c);dm,fm=bg(-c)
vel,R=sy('s R')
zs=s.solve(dm,Z)[0].subs(v,vel)
ws=s.factor(s.solve(fm.subs({Z:zs,v:vel}),w)[0])
son={Z:zs,v:vel,w:ws}
check(ws-2*c*(c-vel)*(1+c*vel)/((1+c*c)**2*(1-vel**2)))
plus=s.factor((fp/dp).subs(son))
vec=[s.factor((Z*(1+jj-hc)).subs(k,c*c).subs(son)),(1-vel**2)*(plus+R)/2,ws*(1+c*c)*(plus-R)/(2*c)]
poly=s.Poly(sum(q*s.factor((fm-R*dm).diff(var).subs(son)) for q,var in zip(vec,[Z,v,w])),R)
dis=s.factor(poly.discriminant())
check(dis-(((5*k+1)**2*vel**2+c*(12*k**3-6*k*k+16*k+2)*vel+k*(3*k-1)**2)/g**2).subs(k,c*c))
print('Zs ws slope discriminant',zs,ws,dis)
# algebraic metric elimination and linear acoustic correction
A,da,dac,dj,dh=sy('A da dac dj dh')
dL=dj+dac/2-A*da
sol=s.solve(dL+lam*da-dj,da)[0]
check(sol-dac/(2*(A-lam)))
check((dh+A*da-dac/2-dh-lam*da).subs(da,sol))
du,dv,e=sy('dw dv eps')
for b in (c,-c):
    d,F=char(b)
    corr=s.diff(F.subs({J:L+e*lam*da,U:e*lam*du/w,V:e*lam*dv/(1-v*v)}),e)+lam*da*Z*(v+b)
    check(corr+lam*Z*(1+b*v)*(dv/(1-v*v)+b/(1+c*c)*(du/w-2*da)))
# Linearize the characteristic rows themselves, keeping P and Q as
# independent derivatives. Solve for D(delta beta), D(delta log w).
dZ,dP,dQ=sy('dZ dP dQ')
def vary(expr):
    return sum(expr.diff(i)*j for i,j in [(Z,dZ),(w,du),(v,dv),(J,dj),(L,dj-lam*da),(H,dh+lam*da),(P,dP),(Q,dQ),(U,lam*du/w),(V,lam*dv/(1-v*v))])
def wavevariation(b):
    d,F=char(b)
    return vary(d*(P+b*Q/(1+c*c))-F).subs({U:0,V:0,J:L})
# Derivative matrix and the complete inhomogeneous linearized rows
lin=s.Matrix([wavevariation(c),wavevariation(-c)])
cmat=lin.jacobian([dP,dQ])
forcing=-lin.subs({dP:0,dQ:0})
check(cmat.det()+2*c*dp*dm/(1+c*c))
dcols=cmat.inv()*forcing
check((dcols[0]+c*dcols[1]/(1+c*c))*dp-forcing[0])
check((dcols[0]-c*dcols[1]/(1+c*c))*dm-forcing[1])
check(vary(Z*(1+L-H))-(dZ*(1+L-H)+Z*(dj-dh-2*lam*da)))
print('linearized characteristic matrix',cmat)
# residuals with the missing radial log derivative restored
C,Cx,Tau=sy('C Cx Tau')
shift={L:L+C,H:H+C,J:J+C}
e1,m1=[s.factor(q.subs(shift)-q) for q in (en,mo)]
check(-(e1+v*m1)/(1-v*v)-(1-k)*Z*C)
for i,j,h in [(0,0,-1),(1,0,x),(1,1,1)]:
    q=res[i,j].subs({a.diff(r):a*L/r,al.diff(r):al*H/r,a.diff(t):a*x*J/r})
    check((q.subs(shift)-q)*r*r*a*a/2-h*C)
# divergence of mixed residual, units 2x/(Ar^3), E^t_r fixed by symmetry
E=s.zeros(4);E[0,0]=-C;E[1,1]=C;E[1,0]=x*C;E[0,1]=-a*a*x*C/al**2
conn=sum(G[j][j][b]*E[b,0]-G[b][j][0]*E[j,b] for b in I for j in I)
aT,aR,hR=sy('aT aR hR')
conn=s.cancel((conn*r/x).subs({a.diff(t):x*a*aT/r,a.diff(r):a*aR/r,al.diff(r):al*hR/r}))
bian=-(Cx+lam*C-2*aT*C)+Cx+C-(2*aR+2)*C+conn+w*(1-k)*C
check(bian.subs(aT,aR)-C*(1-lam+hR-aR+(1-k)*w))
check(bian.subs({aR:ell+C,hR:hh+C})-(a*a-lam)*C)
print('Bianchi factor (actual radial lapse derivative hR)',s.factor(bian.subs(aT,aR)))
# t -> t + eps T^(1-lambda) at fixed r
T0=sy('T0',positive=True)
te=T0-e*T0**(1-lam)
for var,scale,extra in [('z',0,1),('B',1,0),('u',2,0)]:
    q=s.Function(var)
    actual=(T0/te)**scale*q(x*T0/te)/te.diff(T0)**extra
    check(actual.diff(e).subs(e,0).doit()*T0**lam-x*q(x).diff(x)-(scale+extra*(1-lam))*q(x))
# z=a/alpha inherits the reciprocal Jacobian of the time map.
print('gauge checked')
# Static equations and first variation of projected Euler
M,Mr,N,B,eta,xi,acc,dr,dp0,dp1,dN=sy('M Mr N B eta xi acc dr dp0 dp1 dN')
A=1/(1-2*M/r)
static={v:0,a.diff(r):a*B,al.diff(r):al*N,a.diff(t):0}
check(res[0,0].subs(static).subs({B:A*(Mr/r-M/r**2),a:s.sqrt(A)})-2*(4*pi*r*r*rho-Mr)/r**2)
check(res[1,1].subs(static).subs({N:A*(M/r**2+4*pi*r*p),a:s.sqrt(A)}))
h=rho+p
check(force.subs({v:0,al.diff(r):al*N}).doit()/r-h*N-p.diff(r))
# Infer the mass variation from the mixed flux equation, with
# v = a xi_t / alpha, m_t = r a_t / a^3.
xidot,mt=sy('xidot mt')
flux=res[1,0].subs({a.diff(t):e*mt*a**3/r,v:e*a*xidot/al})
check(s.solve(flux.diff(e).subs(e,0),mt)[0]+4*pi*r*r*h*xidot)
ff=force.subs({v.diff(t):-e*eta*a*xi/al,v.diff(r):0,v:0,al.diff(r):al*(N+e*dN),a.diff(t):0,p.diff(t):0,p.diff(r):-s.Symbol("h0")*N+e*dp1},simultaneous=True)
ff=ff.subs({rho:rho+e*dr,p:p+e*dp0},simultaneous=True)
check(ff.diff(e).subs(e,0)/r-(-eta*h*a*a*xi/al**2+dp1+(dr+dp0)*N+h*dN))
# replace background functions by independent jet coordinates
rho,p,a,al,cs,cs1,z,z1,z2=sy('rho p a alpha cs2 cs2prime zeta z1 z2')
h=rho+p;F=al/r**2
A=a*a
S=A*(M/r**2+4*pi*r*p)
B=A*(4*pi*r*rho-M/r**2)
def D(q):
    rules={r:1,M:4*pi*r*r*rho,al:al*N,a:a*B,p:-h*N,rho:-h*N/cs,cs:cs1,z:z1,z1:z2}
    if N in q.free_symbols:rules[N]=D(S)
    return sum(q.diff(var)*u for var,u in rules.items())
dm=-4*pi*r*r*h*F*z
dr=D(dm)/(4*pi*r*r);dp0=dr*cs
dn=S.diff(p)*dp0+S.diff(M)*dm+S.diff(a)*a**3*dm/r
acc=-eta*h*A*F*z/al**2+D(dp0)+(dr+dp0)*N+h*dn
P=a*al**3*h*cs/r**2
Q=a*al**3*h*(N*N+4*N/r-8*pi*A*p)/r**2
W=a**3*al*h/r**2
check((a*al**2*acc+D(P*z1)+(Q+eta*W)*z).subs(N,S))
print('TOV and pulsation P Q W',P,Q,W)
b,n,y,gR=sy('b n y gR',positive=True)
check(s.simplify((y**-2*(y**b).diff(y)).diff(y)/y**(b-4))-b*(b-3))
check(s.simplify((y**(n+1)*(y**b).diff(y)).diff(y)/y**(n+b-1))-b*(b+n))
p0,b0,z0,zr=sy('p0 b0 z0 zr')
leading=(p0*y**(n+1)*(-zr)).diff(y)+b0*y**n*z0
check(s.solve(leading,zr)[0]-b0*z0/(p0*(1+n)))
for d in [1,2]:
    p=y**(3*d-1);rho=y**(2*d-1)
    H=s.factor(p.diff(y)/(p+rho)); cs=s.factor(p.diff(y)/rho.diff(y))
    print('d',d,'enthalpy derivative',H,'Cowling factor',s.factor(y*H/cs))
    check(H-(3*d-1)*y**(d-1)/(1+y**d))
    check(y*H/cs-(2*d-1)/(1+y**d))
    check(s.limit(cs.diff(y)/H,y,0)-s.Rational(d,2*d-1))
print('centre, surface indices and physical vacuum verified')
