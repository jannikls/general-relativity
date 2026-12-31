"""Real Kundt. Derive first, normalize second. Independent projection by resultants."""
from spin import *
Z,K,f,c,cc,xi,M,ec,eS,PS,pN,eta=sy("Z K f c cc xi M ec eS PS pN eta")
x,y,a,b,h,g,z,u,mu=sy('x y a b h g z u mu')
def comm(i,j,wt,F,*grad):
    return bracket(i,j,*wt,F,grad).subs(kund)
def act(table):return lambda F:deriv(F,table)
def at(F):return s.cancel(F.subs({X:x,Y:y,A:a,C:b,c:h,cc:g,xi:z,t:1,B:1}))
def solve1(F,v):return s.cancel(s.solve(F,v)[0])
# In the transverse frame recover transport from unnormalized slots.
targets=[0,0,X,0,-3*X*Z/2]
bq=[v.subs(kund) for v in divergence(targets,linvals)]
print('Bianchi transverse',bq)
for row,var,value in [(1,'pX',0),(2,'EX',3*A*X),(5,'eX',3*t*X),(6,'PX',3*m*X),
                       (3,'pZ',-2*S),(7,'eZ',-2*t*Z-2*N)]:
    eq('Bianchi '+var,solve1(bq[row].subs({sy('pX'):0,sy('eX'):3*t*X}),sy(var)) if var not in ('pX','eX') else solve1(bq[row],sy(var)),value)
gradX=(0,3*t*X,3*A*X,3*m*X)
eq('pA',comm(p,E,(0,0),X,*gradX))
eq('pm',comm(p,P,(0,0),X,*gradX)/(3*X),t*B-A*C)
eq('eA=Et',comm(e,E,(0,0),X,*gradX))
eq('Et',solve1(ric(E,P).subs(kund),sy('Et')),t*B+X)
eq('et',solve1(ric(e,P).subs(kund),sy('et')),t*t)
eq('pS',solve1(ric(p,E,True).subs(kund),sy('pS')),sy('EA')-A*A)
eq('PS-EN',solve1(ric(E,P,True).subs(kund).subs(V,-3*X*Z/2),sy('PS'))-sy('EN'),(m+mb)*S-(A+B)*N-3*X*Z/2)
rho1=t*B-A*C
e0={A:t*B+X,C:C*C+cc,t:t*t,B:B*t+Y,X:3*t*X,Y:3*C*Y}
E0={A:A*A+c,C:t*B+Y,t:B*t+X,B:B*B,X:3*A*X,Y:3*B*Y}
eq('pc',comm(p,E,(-1,1),A,0,e0[A],E0[A],0))
dc=comm(e,E,(-1,1),A,0,e0[A],E0[A],0)+deriv(e0[A],E0)-deriv(A*A,e0)
eq('ec',dc,B*(2*t*B+X)-A*(2*t*B+Y))
n1=solve1(4*t*S-2*pN+2*eS-comm(p,e,(-4,0),Z,-2*S,0,0,0),pN)
eq('pN',n1,eS+(2*t-C)*S)
# A Maxwell derivatives, both signs
ell,nn=sy('ell nn')
for sign in [1,-1]:
    def DF(i,F):
        return deriv(F,{K:[ell,nn-t*K,0,0][i],f:implicit(i,f)})
    maxa=[v.subs(kund) for v in divergence([0,f,sign*K*f],DF)]
    sol=s.solve(maxa,[implicit(i,f) for i in range(4)],dict=True)[0]
    for i,val in enumerate([0,2*t,2*A+sign*ell,2*m+sign*nn]):
        eq('A Maxwell '+str(sign)+directions[i],sol[implicit(i,f)]/f,val)
for i,j,val in [(p,E,0),(e,E,0),(e,P,t*nn),(E,P,B*nn)]:
    eq('A closure '+directions[i]+directions[j],comm(i,j,(0,0),1,0,0,0,nn).subs(S,0) if j==P else comm(i,j,(0,0),1,0,0,ell,nn),val)
# p(-S/K)=0, e ell=0. S=-K ell gives c=-ell² and ec=0.
eq('c from p ell',solve1(-c/K+S*ell/K**2,c).subs(S,-K*ell),-ell**2)
# N=-nK, En=B n, PS=0
EK=solve1(-B*nn*K-nn*eta-(A+B)*(-nn*K)-3*X*K*K/2,eta)/K
eq('ElogK',EK.subs(nn,u*t*K),A-3*X/(2*t*u))
du=at(u*(t-e0[t]/t-t*(u-1))/t)
Eu=u*(B-E0[t]/t-EK.subs(nn,u*t*K))
eq('du',du,u-u*u)
curl=deriv(A-3*X/(2*t*u),{**e0,u:t*du})-deriv(t*(u-1),{**E0,u:Eu})-comm(e,E,(-2,0),1,0,0,0,0)
F=(a-1)*u*u+(2+x)*u-3*x/2
print('A curl',s.factor(at(curl)))
# B: let f be F0 so actual Maxwell top component is Z*f.
def op(i,H):
    return deriv(H,{Z:[-2*S,-2*t*Z-2*N,sy('EZ'),sy('PZ')][i],f:implicit(i,f)})
maxb=[v.subs(kund) for v in divergence([Z*f,0,-Z*Z*f/4],op)]
sol=s.solve(maxb,[sy(i) for i in ('pf','ef','EZ','PZ')],dict=True)[0]
for stri,val in [('pf',0),('ef',5*t*f),('EZ',(A-xi)*Z),('PZ',M*Z)]:
    eq("B "+stri,sol[sy(stri)].subs({sy('Ef'):f*xi,sy('Pf'):f*(m-M)}),val)
gF=(0,5*t,xi,m-M)
exi=comm(e,E,(6,0),1,*gF)+5*E0[t]
eq('pxi',comm(p,E,(6,0),1,*gF))
eq('exi',exi,5*t*B+11*X)
m1=rho1-comm(p,P,(6,0),1,*gF)
gZ=(-2*S,-2*t*Z-2*N,(A-xi)*Z,M*Z)
ES=solve1(-2*(A-xi)*S+2*eta-comm(p,E,(-4,0),Z,*gZ),eta)
eq('ES',ES,(2*A-xi)*S)
Dc=(2*A-xi)*c-comm(p,E,(-3,1),S,c,eS,ES,PS)
eq('Ec',Dc,(3*A-xi)*c)
ps=solve1(m1*Z-2*M*S+2*PS-comm(p,P,(-4,0),Z,*gZ),PS)
eq('PS',ps,M*S+(A-B)*N+(t*B-X)*Z)
reject('PS curvature sign',s.expand(ps-M*S-(A-B)*N-(t*B+X)*Z))
de=act({**e0,c:dc,xi:exi})
De=act({**E0,c:Dc})
n2=dc+2*(t-C)*c
cp=comm(p,P,(-3,1),S,c,eS,ES,PS)
P2=deriv(cp,{S:c,eS:dc-C*c})+comm(p,P,(-2,2),c,0,dc,Dc,0)
Bhor=at(de(Dc)-De(dc)-comm(e,E,(-2,2),c,0,dc,Dc,0))
Brad=at(2*m1*c+(A-B)*n2-2*(t*B-X)*c-P2)
J=at(dc)
eq("J",J,2+x-a*(2+y))
B0=3*x+y-4
eq('B radial',Brad,3*((a-1)*J+B0*h))
eq('B horizontal',Bhor,(2*a-3-z)*J-3*(2*x-y)*h)
# Determine invariant table by quotient rule before evaluating.
invariants={x:X/(t*B),y:Y/(t*B),a:A/B,b:C/t,h:c/B**2,z:xi/B}
dtab={k:at(de(v)/t) for k,v in invariants.items()}
Dtab={k:at(De(v)/B) for k,v in invariants.items() if k!=z}
print('quotient derivatives',dtab,Dtab)
d=act({**dtab,u:du});D=act(Dtab)
A0=(2+x)/(2+y)
base={a:A0,b:1/A0,h:0,g:0}
eq('D J',D(J).subs(a,A0),-(2+y)*h)
eq('constant forces y=1',dtab[x],x*(1-y))
eq('constant forces a=1',Dtab[x].subs(x,1),3*(a-1))
eq('A angular commutator',at(curl),F/u)
eq('A derivative',d(F)-(1-y-2*u)*F,u*((2+2*x-y)*u-2*x+2*y))
def rev(f):return f.xreplace({x:y,y:x})
def num(f):return s.cancel(f).as_numer_denom()[0]
# Avoid dividing by leading terms: resultant with the simpler linear constraint.
lin=s.cancel((d(F)-(1-y-2*u)*F)/u)
R=s.factor(s.resultant(F.subs(a,A0),lin,u))
print('A independent linear resultant',R)
G=s.groebner([num(R),num(rev(R)),1-sy('q')*x*y*(x-y)*(x+2)*(y+2)],sy('q'),x,y)
assert list(G)==[1]
print('A nonreal saturation',G)
eq('A real',lin.subs(y,x),(2+x)*u)
# J neq 0: tangent to the graph of h,z instead of differentiating E2.
hs=solve1(Brad,h)
zs=solve1(Bhor.subs(h,hs),z)
print('B graph',s.factor(hs),s.factor(zs))
G1,G2=[num((d(expr)-dtab[var]).subs({h:hs,z:zs})) for var,expr in [(h,hs),(z,zs)]]
assert [s.degree(F0,b) for F0 in (G1,G2)]==[1,1]
det=s.diff(G1,b)*G2-s.diff(G2,b)*G1
print('B determinant',s.factor(det))
parts=s.factor_list(det)[1]
Q,=[F0 for F0,i in parts if s.degree(F0,a)==2]
for part,n in parts:
    assert part==Q or part in [y,a-1,B0]
res=s.resultant(Q,num(D(Q).subs(h,hs)),a)
assert res!=0
gcd=s.monic(s.gcd(res,rev(res)),x,y)
eq('generic common component',gcd,(x-1)*(y-1))
print('B degrees before removing common component',s.degree(res,x),s.degree(res,y))
# J=0. Zero shear and nonzero shear derived separately.
ENZ=solve1(de(A-xi)+2*De(t)+2*eta-comm(e,E,(-4,0),1,0,0,0,0),eta)
eq('E(N/Z)',ENZ,t*B+2*X)
Emu=de(2*A-xi)-comm(e,E,(-3,1),1,0,0,0,0)
eq('E(t mu)',Emu,-3*t*B-6*X+Y)
zero1=at((ps/Z).subs({S:0,N:t*Z*u}))
zero2=at(ENZ+t*u*(A-xi)-(A+B)*t*u-3*X/2)
non1=at((m1*S+(A-B)*n1-2*(t*B-X)*S-cp).subs({eS:t*S*mu,c:0})/S)
# p(PS-EN) using the derivative of ps, [p,E]N=-A pN, pS=0
dRic=m1*S+(A-B)*n1-2*(t*B-X)*S-((Emu+2*De(t)-De(C))*S+(t*mu+2*t-C)*ES-A*n1)-2*rho1*S+(A+B)*n1-3*X*S
non2=at(dRic.subs(eS,t*S*mu)/S)
for tag,jj,kk,var,val,n in [('zero',zero1,zero2,u,ENZ,6),('nonzero',non1,non2,mu,Emu,10)]:
    print('J=0 shear',tag,'raw equations',jj,kk)
    jjr,kkr=[s.factor(F0.subs({y:x,a:1,b:1})) for F0 in (jj,kk)]
    print('real',jjr,kkr)
    assert s.solve(jjr,x)==[1]
    vr=solve1(kkr.subs(x,1),var)
    assert s.cancel(kkr.subs({x:1,z:-1}))!=0
    dz=dtab[z].subs({x:1,y:1})
    Dz=(at(val).subs({x:1,y:1})-2*vr)/s.diff(vr,z)
    eq('real Dz '+tag,Dz,-2*z*(z+1))
    # E xi=B²(z+Dz), e xi=5tB+11X. Do not lose B².
    curlxi=at(de(B*B*(xi/B+Dz.subs(z,xi/B)))-De(exi)-comm(e,E,(-1,1),xi,0,0,0,0)).subs({x:1,y:1,a:1,b:1})
    eq("real commutator "+tag,curlxi,-64*(z+1))
    reject("Dz factor mutation "+tag,s.cancel(Dz+z*(z+1)))
    jj,kk=[s.cancel(F0.subs(base)) for F0 in (jj,kk)]
    v0=solve1(jj,var)
    zz=solve1(kk.subs(var,v0),z)
    print('nonreal',tag,'slopes',s.factor(s.diff(jj,var)),s.factor(s.diff(kk.subs(var,v0),z)),'z',s.factor(zz))
    H0=num((d(zz)-dtab[z].subs(z,zz)).subs(base))
    gg=s.gcd(H0,rev(H0))
    assert gg.is_number
    elim=s.factor(s.resultant(H0,rev(H0),x))
    print('unsaturated nonreal resultant',elim)
    assert elim!=0
    q=sy('q')
    tail=s.groebner([H0,rev(H0),1-q*x*y*(x-y)*(x+2)*(y+2)],q,x,y)
    assert tail.is_zero_dimensional and s.degree(list(tail)[-1],y)==n
    print('saturated tail degree',n)
print('KUNDT PASS')
