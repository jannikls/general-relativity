# Arb / exact-rational certificate for Kerr(-Newman)-dS and Kerr statements.  l=G=1.
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
import random,sys
from flint import arb,fmpq,arb_series,ctx
ctx.prec=int(sys.argv[1])
pi=arb.pi(); ok=0; bad=0
def chk(name,c):
    global ok,bad
    ok+=bool(c); bad+=(not c)
    if not c: print('FAIL',name)
q=lambda a,b=1:fmpq(a,b)
A=lambda f:arb(f.p)/arb(f.q) if isinstance(f,fmpq) else arb(f)
# C1 exact rational identity D^2-q^2D-J^2 = D (t-2a^2)^2/(4 Xi^2), D=(G dS/2pi)^2, KN-dS
random.seed(45); n=0
while n<600:
    x=q(random.randint(1,120),200); y=q(random.randint(1,199),200)
    Q2=q(random.randint(0,60),1000) if n%2 else q(0)
    if not x<y: continue
    p=x*y; a2=(p*(1-x*x-y*y-p)-Q2)/(1+p)          # both x,y are roots
    if not a2>0: continue
    f=lambda r:(r*r+a2)*(1-r*r)+Q2
    m=f(x)/(2*x); assert m==f(y)/(2*y)
    dD=lambda r:-4*r**3+2*r*(1-a2)-2*m
    if not(dD(x)>0 and dD(y)<0 and m>0): continue   # x=r_+, y=r_c, subextremal
    Xi=1+a2; X=(1-(x*x+y*y+2*a2)/Xi); D=X*X/4
    J2=a2*m*m/Xi**4; q2=Q2/Xi**2; t=p-(a2+Q2)/p
    chk('sq',D*D-q2*D-J2==D*(t-2*a2)**2/(4*Xi**2))
    chk('X',X==(p+(a2+Q2)/p)/Xi and X>0)
    # dS >= 2 pi M_ext, strict off the lukewarm locus
    Mext2=(A(q2)+(A(q2)**2+4*A(J2)).sqrt())/2
    chk('bound',A(D)-Mext2>0 or t==2*a2)
    n+=1
print('C1 exact identity + strict bound on',n,'random subextremal KN-dS points')
# C2 gradient of S_+ + S_c equals the modular mismatch vector (Kerr-dS), dual numbers
def geo(x,y):
    p=x*y; a2=p*(1-x*x-y*y-p)/(1+p); a=a2.sqrt(); Xi=1+a2; m=(x*x+a2)*(1-x*x)/(2*x)
    dD=lambda r:-4*r*r*r+2*r*(1-a2)-2*m
    bp=4*pi*(x*x+a2)/dD(x); bc=-4*pi*(y*y+a2)/dD(y)
    Om=lambda r:a*(1-r*r)/(r*r+a2)
    return dict(M=m/(Xi*Xi),J=a*m/(Xi*Xi),S=pi*(x*x+y*y+2*a2)/Xi,bp=bp,bc=bc,Op=Om(x),Oc=Om(y),a=a)
def d(x,y,key):
    ctx.cap=2
    gx=geo(arb_series([x,1]),arb_series([y,0])); gy=geo(arb_series([x,0]),arb_series([y,1])); g0=geo(x,y)
    c=lambda s:s.coeffs()[1] if len(s.coeffs())>1 else arb(0)
    F=(lambda g:g[key]) if key!='db' else (lambda g:g['bp']-g['bc'])
    Mx,My,Jx,Jy,Fx,Fy=c(gx['M']),c(gy['M']),c(gx['J']),c(gy['J']),c(F(gx)),c(F(gy))
    det=Mx*Jy-My*Jx
    return (Fx*Jy-Fy*Jx)/det,(Mx*Fy-My*Fx)/det,g0
n=0; small=arb(10)**-40
while n<200:
    x=arb(random.randint(20,500))/1000; y=arb(random.randint(200,990))/1000
    p=x*y; a2=p*(1-x*x-y*y-p)/(1+p)
    if not(x<y and a2>arb('0.0001')): continue
    m=(x*x+a2)*(1-x*x)/(2*x); dD=lambda r:-4*r**3+2*r*(1-a2)-2*m
    if not(dD(x)>arb('0.001') and dD(y)<arb('-0.001')): continue
    SM,SJ,g=d(x,y,'S')
    chk('SM',abs(SM-(g['bp']-g['bc']))<small); chk('SJ',abs(SJ+g['bp']*g['Op']-g['bc']*g['Oc'])<small)
    chk('Omgap',g['Op']-g['Oc']>0)
    chk('v!=0',abs(g['bp']-g['bc'])>0 or abs(g['bp']*g['Op']-g['bc']*g['Oc'])>0)
    n+=1
print('C2 grad(S_+ + S_c) = (b+ - bc, -(b+O+ - bcOc)) on',n,'points, |err|<1e-40; v != 0 at all')
# C3 lukewarm closed forms in J
for k in (1,5,10,15,20,21):
    a=arb(k)/100; s=(1+a*a).sqrt(); p=a*a+a*s; dd=(s*s-4*p).sqrt(); x=(s-dd)/2; y=(s+dd)/2
    SM,SJ,g=d(x,y,'S'); SMM,_,_=d(x,y,'db'); J=g['J']; r=J.sqrt()
    w=g['bp']*(g['Op']-g['Oc'])
    for nm,u,v in(('T',g['bp'],g['bc']),('S',g['S'],pi*(1-2*r)),('w',w,pi/r),('M2',g['M']**2,J*(1-J)),('SMM',SMM,-pi*(1-J)/(J*r)),('b',g['bp'],2*pi/dd)):
        chk(nm,abs(u-v)<arb(10)**-35)
    print('C3 a=%.2f'%(k/100),'J',J.str(10,radius=False),'S/S_dS',(g['S']/pi).str(10,radius=False),'lambda',(-w).exp().str(8,radius=False),'S_MM',SMM.str(10,radius=False))
rt=arb(2).sqrt(); a2=(8*rt-11)/7; Jm=a2/(1+a2)
chk('Jmax',abs(Jm-(3-2*rt)/4)<small); lm=(-2*pi*(rt+1)).exp(); chk('lmax',abs(lm-(-pi/Jm.sqrt()).exp())<small)
print('C3 J_max=(3-2sqrt2)/4 =',Jm.str(15),' lambda_max=exp(-2pi(1+sqrt2)) =',lm.str(12),' S_min/S_dS=2-sqrt2 =',(2-rt).str(12))
# C4 rotating Nariai: f(alpha)=[2(1-al)-sqrt(1-14al+al^2)]/(3(1+al)), al=a^2; compare with J bound
for al in ('0','0.001','0.01','0.03','0.05','0.07'):
    al=arb(al); disc=(1-14*al+al*al).sqrt(); r2=((1-al)+disc)/6; f=(2*(1-al)-disc)/(3*(1+al))
    m=r2.sqrt()*(1-al-2*r2); J=al.sqrt()*m/(1+al)**2
    chk('nar',f-2*J.sqrt()>0)
    print('C4 al',al.str(4,radius=False),'J',J.str(10,radius=False),'deficit/S_dS',f.str(12,radius=False),'2sqrtJ',(2*J.sqrt()).str(10,radius=False))
al=7-4*arb(3).sqrt(); chk('ultra',abs(2*(1-al)/(3*(1+al))-1/arb(3).sqrt())<small)
r2=(1-al)/6; Ju=al.sqrt()*r2.sqrt()*(1-al-2*r2)/(1+al)**2; print('C4 ultracold J',Ju.str(14),'deficit 1/sqrt3',(1/arb(3).sqrt()).str(12),'2sqrtJ',(2*Ju.sqrt()).str(12))
# C5 flat Kerr energy-only clock: lambda=exp(-2 pi chi/sqrt(1-chi^2)); half-value spin
for c in ('0.01','0.1','0.3','0.5','0.7','0.9','0.998'):
    c=arb(c); M=arb(1); rp=1+(1-c*c).sqrt(); kap=(1-c*c).sqrt()/(2*rp); Om=c/(2*rp); w=2*pi*Om/kap
    chk('w',abs(w-2*pi*c/(1-c*c).sqrt())<small); print('C5 chi',c.str(4,radius=False),'beta*Omega_H',w.str(10,radius=False),'lambda',(-w).exp().str(8,radius=False))
u=arb(2).log()/(2*pi); print('C5 lambda=1/2 at chi =',(u/(1+u*u).sqrt()).str(14))
# C6 observer trace: trace = sum_j exp(-b j^2/2I); Poisson check; SO(3) multiplicity
for z in ('0.1','1','5'):
    z=arb(z); th=sum(((-z*j*j/2).exp() for j in range(-120,121)),arb(0)); du=(2*pi/z).sqrt()*sum(((-2*pi*pi*j*j/z).exp() for j in range(-60,61)),arb(0))
    chk('theta',abs(th-du)<arb(10)**-30)
    s1=sum(((2*l+1)*(-z*l*(l+1)/2).exp() for l in range(0,160)),arb(0)); s2=sum(((2*l+1)**2*(-z*l*(l+1)/2).exp() for l in range(0,160)),arb(0))
    print('C6 beta/I',z.str(3,radius=False),'U(1) trace',th.str(12,radius=False),'SO(3): sum(2l+1)',s1.str(10,radius=False),'sum(2l+1)^2',s2.str(10,radius=False))
print('CHECKS passed',ok,'failed',bad); sys.exit(bad>0)
