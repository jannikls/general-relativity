# Rescaled gamma moments on an inclusive cover using the rational polynomials in data/poly.json.
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
from flint import arb,ctx
import json,sys
ctx.prec=int(sys.argv[1])
assert ctx.prec in (256,512)
PB,PF,PG=json.load(open('data/poly.json'))
def ev1(P,H,E,dn,dd): # value of (num/c^dn)/(den/c^dd) as function of h and e (e may contain 0)
    assert all(i<=D for P0,D in zip(P,(dn,dd)) for i,j,cc in P0)
    s=lambda T,D:sum((cc*H**j*(E**(D-i) if D>i else arb(1)) for i,j,cc in T),arb(0));return s(P[0],dn)/s(P[1],dd)
def ev2(P,T,J,dn,hn,dd,hd): # c=1/(tau j): c^i h^j / (c^D h^m) = tau^(D-i) j^(D+m-i-j)
    assert all(i<=D and i+j<=D+m for P0,D,m in zip(P,(dn,dd),(hn,hd)) for i,j,cc in P0)
    s=lambda L,D,m:sum((cc*(T**(D-i) if D>i else arb(1))*(J**(D+m-i-j) if D+m-i-j>0 else arb(1)) for i,j,cc in L),arb(0));return s(P[0],dn,hn)/s(P[1],dd,hd)
hi=lambda x:x.upper()
S3=arb(3).sqrt()/4
def m4(n,R,d): return 3*n*(n+2)/R**4+8*n*d/R**3+6*n*d*d/R**2+d**4       # c^4 E_Gamma (y-n/R+d/c)^4, R in units of c
def part1(k,E):
    """k integer, e in E (may contain 0): r/e and (rho+6c-5-3k-(3/4)k^2 e)/e, each divided by its majorant"""
    s=(1-k*E).sqrt();H=k/(1+s);n=arb(k+1);R=2-H*E+E+(8*H+3)*E*E/4;tau=H*E
    bc=ev1(PB,H,E,5,7)*E;g=ev1(PG,H,E,5,4);of=n/R-H                       # b*c ; A(2c-A)/c ; (n/R-tau)*c
    nk=1-(k+4)*E*E*(n/(R*R)+of*of)/(2-tau)**2
    r=g*m4(n,R,bc).sqrt()/nk.sqrt();f=ev1(PF,H,E,9,10);v2=n/R**2+bc*bc
    lowv=v2-(k+4)*E*E*(m4(n,R,bc)+m4(n,R,of))/2/(2-tau)**2
    P=f+arb(k*k)/4-(g*(v2/nk)).union(g*lowv)
    return hi(r/(S3*(k+1)*arb(k+1).sqrt()*arb(k+3).sqrt())),hi(abs(P)/(k+1+arb(k)**3*E/2)),nk
C=arb(201)/100;A6=arb(36)/1000
def one(T,J):
    e=T*J;kh=2-T;nh=kh+J;R=2-T+e+(8*T+3*e)*e/4;bc=ev2(PB,T,J,6,1,7,1);g=ev2(PG,T,J,5,1,4,0);of=(1-T-(8*T+3*e)*T/4)/R
    q4=lambda d:3*nh*(nh+2*J)/R**4+8*nh*d*J/R**3+6*nh*d*d*J/R**2+d**4*J*J
    kk4=kh+4*J;nk=1-kk4*T*T*(nh/(R*R)+of*of*J)/(2-T)**2;v2=nh/R**2+bc*bc*J;lowv=v2-kk4*T*T*(q4(bc)+q4(of))/2/(2-T)**2
    Pt=ev2(PF,T,J,9,3,10,1)+kh*kh/4-(g*(v2/nk)).union(g*lowv);r=g*q4(bc).sqrt()/nk.sqrt()
    return hi(abs(Pt))/((C*(J*nh+kh**3*T/2)+A6*kh*kh)).lower(),nk.lower(),hi(r/(S3*nh*nh.sqrt()*(kh+3*J).sqrt()))

def verify():
 rr=ss=arb(0);nn=arb(1);cnt=0
 for k in range(41):
  d=max(6,2*k); cells=96
  for i in range(cells):
   x=arb(i).union(arb(i+1))/(d*cells)
   r,s,n=part1(k,x)
   assert r<arb(137)/100 and s<C and n>0,(k,i,r,s,n)
   rr=max(rr,r);ss=max(ss,s);nn=min(nn,n.lower());cnt+=1
 print('k=0..40',cnt,'r',rr.str(9),'s',ss.str(9),'norm',nn.str(9))
 rr=ss=arb(0);nn=arb(1);cnt=0
 for i in range(320):
  for j in range(24):
   s,n,r=one(arb(i).union(arb(i+1))*15/32000,arb(j).union(arb(j+1))*2/(39*24))
   assert s<1 and r<arb(137)/100 and n>0,(i,j,s,n,r)
   rr=max(rr,r);ss=max(ss,s.upper());nn=min(nn,n.lower());cnt+=1
 print('k>=41',cnt,'r',rr.str(9),'s/C',ss.str(9),'norm',nn.str(9))
verify()
