"""Independent two-centre Frobenius matching for the *linear* interior ODE.
The two solutions are only needed at x=e*z=1/2. No log derivative, fitted path
or Taylor-box code. Arb encloses a point in each selected original parameter box.
"""
from pathlib import Path
from flint import arb as R, acb as C, ctx
import sys
def must(b,m):
 if not b: raise ArithmeticError(m)
def sum_series(nu,A,B,C2,D,E,N):
 # f=x^nu sum a_n x^n ; store terms already multiplied by 2^-n
 prev,now=C(0),C(1)
 s,w=C(1),C(nu)
 for n in range(1,N+1):
  j=nu+(n-1)
  top=2*(j*(B+1-j)+D)*now+((j-1)*C2+E)*prev
  prev,now=now,-top/(4*(j+1)*(j+A))
  s+=now; w+=(nu+n)*now
 # For n>N, Re(n+nu)>=n and Re(n-1+nu+A)>=n-2.
 # Normalized coefficient sum below rho, for the recurrence on terms.
 r=R(1)/N; J=1+abs(nu)*r
 rho=((2*(J*(J+abs(B+1)*r)+abs(D)*r*r)+J*abs(C2)*r+abs(E)*r*r)/(4*(1-2*r))).upper()
 must(rho<1,'contraction')
 m=max(abs(prev).upper(),abs(now).upper()); geom=rho/(1-rho)
 def pad(err):
  a=R(0,err.upper())
  return C(a,a)
 return s+pad(2*m*geom),w+pad(2*m*geom*(N+abs(nu)+2/(1-rho)))
def point(eps,p,t,beta):
 e=eps/2; P=p/e; H=1/e**2; B=beta/e; i=C(0,1)
 N=int(5*float(H))+600
 o,do=sum_series(C(0),-1-i*(t+P+H),2+i*(P+2*H),-i*H,B-i*(3*P/2+3*H),3*i*H,N)
 v,dv=sum_series(2-i*t,-1+i*t,2+i*P,i*H,B-3*i*P/2,-3*i*H,N)
 # Abel W = const x^(1-it) (1-x)^(1+i(t+P+H)) exp(i H x)
 # constant = (2-it) S(0), with S(1)=1. Absolute factors 1/4 cancel.
 T=t+P+H
 weight=T*(1+T**2)
 amp=weight*abs(2*(o*dv+do*v))**2/(4+t*t)
 return N,amp/(1+t*t)-t/(1-(-2*R.pi()*t).exp())
def solve(key,index,where):
 path=dict(gain='gain.rows',d='ltabrows.txt',x='ltabrowsx.txt')[key]
 fields=list(map(int,Path('data',path).read_text().splitlines()[index].split()))
 pars=[(R(fields[j])*(4-where)+R(fields[j+1])*where)/(4*(10**6 if key=='gain' else 10**4)) for j in range(0,8,2)]
 if key=='gain':
  a,u,ds,eta=pars; sig=ds+fields[8]*a; d=(1-a**2).sqrt()
  w=u/a**2; rm=a**2/(1+d)
  ep=1/(w*d).sqrt()
  pars=[ep,2*rm*w*ep,(2*rm*w-2*a-sig)/d,(3*(a+sig-2*u+sig**2/(4*u))+eta)/(2*a)*ep]
 N,value=point(*pars)
 lower=max(R(Path('data',key+str(p)+'.txt').read_text().splitlines()[index].split()[1]).upper() for p in (256,512))
 must(value.is_finite() and value.rad()<R('1e-18') and value>lower,(key,index,value,lower))
 print(key,index,where,'/4','N',N,'bits',ctx.prec,'D',value.str(20),'lower',lower.str(14),'sentinel' if lower<=-9 else 'PASS',flush=True)
for key,indices in [('d',[1075,1256,1787,2315,*range(2159,2592,48)]),('x',[528,614,703,736,879]),('gain',[387,1073,1074,1109,809,855,1190])]:
 for n in indices:
  ctx.prec=1024 if key!='gain' else 4096
  solve(key,n,2)
  if n in [1075,1074,614]:
   for w in [1,3]:solve(key,n,w)
ctx.prec=8192
solve('gain',181,4)
print('independent linear matching complete')
