"""Nonzero rho. Formal Laurent identities with independent first jets."""
from spin import *
U,Uc,O,w,h,l,Y0,R,Rc,K,ds,dh,dw=sy('U Ub O w h s y R Rb k Ds Dh Dw')
q=rb
psi=r**3*U
mc= r*Rc-q*(q+r)*Uc/2
mu= q*R-r*(r+q)*U/2
qr=r/(1+O*r)
def red(f):return s.cancel(f.subs(q,qr))
def rad(f):return deriv(f,{r:r*r,q:q*q})
def integrate(rhs,power,constant):
    return s.expand((s.integrate(s.expand(rhs*r**(power-2)),r)+constant)/r**power)
def angular(f):return r*deriv(f,{r:w*r*r,U:h*U,l:ds,h:dh,w:dw})
c=integrate(2*angular(psi)/(3*psi),1,l)
b=integrate(angular(c*psi)/psi,2,Y0)
pp=3*psi*c/2
vv=3*psi*b/2
kap=integrate(-pp,0,K)
print('Integrated c,b,kappa prime',c,b,kap)
tab={X:psi,Y:Uc*q**3,m:mu,mb:mc,N:kap,W:pp,V:vv}
pr=r*mc-psi
tr=r*r*(Rc-(r*U+q*Uc)/2)
eq('Held frame p tau',ric(p,P).subs(specialized({**adapt,t:0,B:0})), -r*C)
eq('Held frame e tau',ric(e,P).subs(specialized({**adapt,t:0,B:0})), -r*Sb)
eq('p Omega',rad(1/q-1/r))
eq('Tr',pr+r*(U*r*r+Uc*q*q)/2,tr)
eq('TO',tr/r**2-(R-q*Uc/2-r*U/2),Rc-R)
eq('pm',rad(mu),q*mu-psi)
eq('pN',rad(kap),-pp)
eq('p, E preserve scaled derivative',rad(angular(psi))-angular(rad(psi)),r*angular(psi))
eq('p,T on p constants',rad(U*r*r/2)-psi)
eq('radial graded integration',rad(c)+r*c,2*angular(psi)/(3*psi))
eq('radial highest',rad(b)+2*r*b,angular(c*psi)/psi)
# upper eE and EP restore the Ricci constants.
dr,dk=sy('DR Dk')
r1=angular(mu)+r*q*dr+kap*(r-q)+pp
r2=angular(kap)+r*dk+vv
eq("DR",red(r1)/(r*qr),dr+O*K+3*U*l/2)
eq("Dk",r2/r,dk+3*U*Y0/2)
i,j,bP,bE,df=sy('i j PF EF pF')
raw=lambda I,J,ii,jj,grad:s.cancel(bracket(I,J,ii,jj,1,grad).subs(held).subs(tab))
def shift(i,j):return (i*U*r*r+j*Uc*q*q)/2
eq('[d,D] arbitrary weight', red(raw(e,E,i,j,[0,0,0,bP])/(r*q)-O*(bP+shift(i,j))),i*R-j*Rc)
eq('[T,D] arbitrary weight',red((raw(P,E,i,j,[0,0,bE,bP])-pr*bE/r+(shift(i-2,j)-shift(i,j))*bE-angular(shift(i,j)))/r),i*K)
# e r=0, E q=0, Er=w r^3. Compute dW from the unscaled bracket acting on r.
eq('dW from horizontal bracket',red(bracket(e,E,1,1,r,[r*r,0,w*r**3,pr]).subs(held).subs(tab)/(q*r**3)),U-Uc+2*O*Rc)
# Coefficient extraction is a rational-function identity, no limit in the physical region.
def low(f,n):return s.cancel(red(f)/r**n).subs(r,0)
tu,ts,u,j0,de,de2,th,tw,ty=sy('TU Ts u j de de2 Th Tw Ty')
def time(F):return deriv(F,{r:tr,U:tu,l:ts,h:th,w:tw,Y0:ty,ds:de2})
def ang(F):return q*deriv(F,{l:u,h:de,w:U-Uc+2*O*Rc,Y0:j0,ds:de2})
eq('Bianchi TU',low(ang(pp)-time(psi)+3*mu*psi,3),3*U*u/2-tu)
eq('Bianchi Ts',low(ang(vv)-time(pp)+shift(-2,0)*pp-3*kap*psi+4*mu*pp,2),3*(U*j0-l*tu-U*ts)/2)
# A: direct Maxwell residuals
L0,Df,dL,Tf=sy('L Df dL Tf')
xx=integrate(2*w*r*r+r*Df,1,L0)
eq('A angular integration',xx,L0/r+Df+w*r)
eq('A e ratio',low(q*(dL/r+de+r*(U-Uc+2*O*Rc))-Tf-2*tr/r+shift(-2,-2)+2*mu,0),dL-Tf)
a,v,J,Z=sy('a v j Z')
G=s.expand((b-c*c)*r*r)
print("G",G)
coef=s.Poly(G+(a+v*r)**2,r).all_coeffs()
sol=s.solve(coef,[dw,dh,ds,Y0],dict=True)[0]
print('all split constraints',sol)
for key,val in zip([dw,dh,ds,Y0],[w*h,h*h/3+3*w*l-3*v*v,h*l/3-2*v*a,l*l-a*a]):
    eq('coefficient '+str(key),sol[key],val)
# reconstruct differentiated constraints with independent jet variables
du,Th,Tw,Ts,dH,dv=sy('Du Th Tw Ts dh dv')
d={l:u,a:J,w:U-Uc+2*O*Rc,h:dH,v:dv,U:0}
D={l:sol[ds],h:sol[dh],w:sol[dw],R:-O*K-3*U*l/2,Rc:Z,O:w,U:h*U,Uc:0,u:du}
def hor(z,I,H,timeval):return deriv(D[z],d)-deriv(d[z],D)-(O*timeval+(I*R-H*Rc)*z)
# [d,D] log U, [d,D] log f+, and [T,D] log U, [T,D] O
first=[dH-3*O*u/2-3*(Rc-R),2*dH/3+dv-O*(u+J)-2*(Rc-R),
       Th-3*du/2+3*K,Tw-Z+D[R]+K*O,Ts+3*l*u/2-deriv(sol[Y0],d)]
V0=s.solve(first,[dH,dv,Th,Tw,Ts],dict=True)[0]
d.update({h:V0[dH],v:V0[dv]})
# substitute hor for s before d and D are used on h,W
V0[du]=s.solve(hor(l,-1,1,V0[Ts]),du)[0]
print('jet solution',V0)
def sub(f):return s.cancel(f.subs(V0,simultaneous=True).subs(V0))
A1=sub(hor(h,-2,0,V0[Th]))
A2=sub(hor(w,-3,-1,V0[Tw]))
eq("dDh",2*A1,3*w*u+4*h*Rc-3*U*l-6*Uc*l-6*Z)
eq("dDW-O dDh",A2-O*A1,Uc*(3*O*l-h))
reject("alignment 4 instead of 3",(A2-O*A1).subs(h,4*O*l))
eq("split",(D[h]-3*deriv(O*l,D)).subs(h,3*O*l),-3*v*(v-2*O*a))
eq("time",sub(V0[Th]-3*(Rc-R)*l-3*O*V0[Ts]).subs(h,3*O*l),-3*(K-R*l-J*(2*O*a-v)))
eq("D(k-Rs)",(-3*U*sol[Y0]/2-deriv(R*l,D)).subs({h:3*O*l,K:R*l}),3*U*a*a/2+2*R*v*a)
eq("v=0 leaves properness impossible",(3*U*a*a+4*R*v*a).subs(v,0),3*U*a*a)
eq("nonzero v",(3*U*a*a+4*R*v*a).subs(v,2*O*a),a*a*(3*U+8*O*R))
eq("D(3U+8OR)",deriv(3*U+8*O*R,D).subs({h:3*O*l,K:R*l,U:-8*O*R/3}),8*w*R)
eq("W=0 bracket on O",O*(Rc-R)+(-R+Rc)*O,2*O*(Rc-R))
eq("moving twist obstruction",d[w].subs({U:-8*O*R/3,Uc:8*O*R/3,Rc:R}),-10*O*R/3)
# B: solve the full four-row system directly for the multiplier.
c0,b0,ec,pc0,eb,plog,elog,ec0=sy('c b ec Pc eb PX EX Ec')
f,g,ll,n=sy('f g l n')
Dsets=[{X:3*r*X,c0:2*elog/3-r*c0,b0:ec0+c0*elog-2*r*b0},
       {X:0,c0:2*(plog-3*m)/3,b0:pc0+c0*(plog-4*m)+2*N},
       {X:elog*X,c0:ec0},{X:plog*X,c0:pc0}]
def op(i,F):return deriv(F,Dsets[i])+[f,ll,g,n][i]*F
sys=[F.subs(held)/X for F in divergence([X,X*c0/2,X*b0/4],op)]
ans=s.solve(sys,[f,ll,g,n],dict=True,simplify=False)[0]
disc=b0-c0**2
eq("B p log multiplier",ans[f],2*r+deriv(disc,Dsets[p])/disc)
eq("B e log multiplier",ans[ll],deriv(disc,Dsets[e])/disc)
eq("B E log multiplier",ans[g]-c0*ans[f]/2,-2*elog/3)
eq("B P log multiplier",ans[n]-c0*ans[ll]/2,-2*m-Dsets[e][c0])
reject("drop h in full E equation",(-2*elog/3+2*w*r*r).subs(elog,angular(psi)/psi))
for degree in range(4):
    def series(name):return sum(val*r**i for i,val in enumerate(sy(name+'0:'+str(degree+1))))
    poly=series('g')
    star=poly.coeff(r,degree)
    def top(F,j,expected):
        a0=s.Poly(s.cancel(F*r),r)
        eq('leading power '+str(degree)+' '+str(j),a0.degree(),j+1)
        eq('B degree '+str(degree)+' power '+str(j),a0.LC(),expected*star)
    prime=s.diff(poly,r)
    top(series('D')+w*r*r*prime+(2*h/3+2*w*r)*poly-c*r*prime/2,degree+1,(degree+4)*w/2)
    if degree==3:continue
    rhs=red((series('T')+tr*prime+(2*mu-U*r*r)*poly)/q+(u/r+2*de/3)*poly-c.subs(w,0)*series('d')/2)
    top(rhs,degree+2,-(degree+4)*O*U/2)
    top(rhs.subs({O:0,Uc:U}),degree+1,-(degree+3)*U)
print('OPTICS PASS')
