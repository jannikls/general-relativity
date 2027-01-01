"""Two independent local solutions matched on a complex ray, with residual bounds.
All truncations are handled explicitly. Approximate linear solves merely propose
polynomials which are rechecked with outward rounding."""
from flint import acb as C, arb as B, acb_mat as Mat, acb_series as Series, ctx, fmpq
import sys,json,time,math,functools
t0=time.time()
ctx.prec=int(sys.argv[1]) if len(sys.argv)>1 else 256
N=int(sys.argv[2]) if len(sys.argv)>2 else 300
L=850;ctx.cap=L+4
b=C(34,-34)/100; z=1-b
coeff=json.load(open('data/coeff.json'))['scaled']
s0=C('-0.08896231568893569828046092718452257819698422370016343609','-0.37367168441804183579349200297704827018538804710033778545')
def box(rad):return C(B(0,rad),B(0,rad))
def sup(a):return max(abs(c).upper() for c in a)
def poly(a,y):
 t=0
 for v in reversed(a):t=t*y+v
 return t
def vh(n,y):return (8*n*n*(n+1)+12*n*n*y+18*n*y*y+9*y**3)/(4*(2*n+3*y)**2)
def src(y,J):return sum(poly(a,y)/poly(d,y)*J[i]*J[j] for i,j,a,d in coeff)
def cn():return B(360).sqrt()/12*B(15)/(32*B.pi())*16/3/(B(35)/(2*B.pi())).sqrt()
def sm(s):return 11*s/60+s*s/1080-4*s*s/45-2*s**3/1620+s/360
# Chebyshev expansion on y=b(1+x)/2. DFTs evaluate honest polynomials.
@functools.lru_cache(None)
def nodes(n):return [b*(1+B.cos_pi_fmpq(fmpq(k,n)))/2 for k in range(n+1)]
def transform(a):
 n=len(a)-1; v=C.dft(a+a[-2:0:-1])[:n+1]
 return [w/(2*n if i==0 or i==n else n) for i,w in enumerate(v)]
def val(a,m):
 n=len(a)-1;assert m>=n
 v=[2*a[0]]+a[1:]+[C(0)]*(2*m-2*n-1)+a[-1:0:-1] if m>n else [2*a[0]]+a[1:n]+[2*a[n]]+a[n-1:0:-1]
 return [c/2 for c in C.dft(v)[:m+1]]
def der(a):
 v=[C(0)]*(len(a)+2)
 for k in range(len(a)-1,0,-1):v[k-1]=v[k+1]+4*k*a[k]/b
 v[0]/=2
 return v[:len(a)]
def ab(a):return sum(abs(x) for x in a).upper()
@functools.lru_cache(None)
def differentiation(n):
 y=nodes(n);c=[(-1)**k*(1 if k and k<n else 2) for k in range(n+1)]
 rows=[]
 for i in range(n+1):
  a=[c[i]/((y[i]-y[j])*c[j]) if i!=j else C(0) for j in range(n+1)];a[i]=-sum(a);rows.append(a)
 D=Mat(rows).mid();return D,(D*D).mid()
def proposal(n,s,a0,F=None):
 s=s.mid();D,D2=differentiation(N);M=[];R=[]
 for i,y in enumerate(nodes(N)[:-1]):
  p=y*y*(1-y)/4;d=s+(2*y-3*y*y)/4;v=vh(n,y)
  row=[(p*D2[i,j]+d*D[i,j]).mid() for j in range(N+1)];row[i]=(row[i]-v).mid()
  M.append(row[:-1]);R.append([((F[i] if F else C(0))-a0*row[N]).mid()])
 u=Mat(M).solve(Mat(R),algorithm='approx')
 a=[w.mid() for w in transform([u[i,0] for i in range(N)]+[C(a0)])]
 a[0]=(C(a0)-sum((-1)**k*a[k] for k in range(1,len(a)))).mid()
 return a
def jets(a,s,m):
 h=a;J={0:val(a,m)}; Y=nodes(m)
 G=[val(der(a),m),val(der(der(a)),m),val(der(der(der(a))),m)]
 for j,y in enumerate(Y):
  p=y*y*(1-y)/4;d=(2*y-3*y*y)/4;dd=(2-6*y)/4
  g1,g2,g3=[g[j] for g in G]
  w1=-(1-y)*g1/4
  w2=(1-y)/4*((2-3*y)*g1/4+y*(1-y)*g2/4)
  # W3 = -p[(d^2+p dd)g'+3 p d g''+p^2 g'''] / y^4
  w3=-(1-y)/4*((2-3*y)**2/16*g1+(1-y)/4*dd*g1+3*d*(1-y)/4*g2+p*(1-y)/4*g3)
  w=[J[0][j],w1*y**2,w2*y**3,w3*y**4]
  for k,wk in enumerate([w1,w2,w3],1):
   J.setdefault(-k,[]).append(wk)
   J.setdefault(k,[]).append(sum(math.comb(k,i)*s**(k-i)*(-1)**i*w[i] for i in range(k+1)))
 return J
def forcing(a,s,m):
 J=jets(a,s,m)
 return [src(y,{k:v[i] for k,v in J.items()}) for i,y in enumerate(nodes(m))]
def res(a,n,s,F=None):
 # Denominator cleared, degree <= 2N+40. Chebyshev l1 bounds every point.
 m=(2*N+48) if F else N+12; g=val(a,m);dg=val(der(a),m);ddg=val(der(der(a)),m)
 w=[]
 for i,y in enumerate(nodes(m)):
  v=y*y*(1-y)/4*ddg[i]+(s+(2*y-3*y*y)/4)*dg[i]-vh(n,y)*g[i]-(F[i] if F else 0)
  den=(1+3*y/4)**(6 if F else 2)*(1+y/6)**(2 if n==9 else 0)
  w.append(v*den)
 return ab(transform(w))
def outer(a,n,s,a0,F=None,extra=0,verbose=True):
 r=res(a,n,s,F);boundary=abs(sum((-1)**k*c for k,c in enumerate(a))-a0)
 # vh<=2.1,5.6 on this segment. Green kernel bounded by 1/|s|.
 vmax=vh(n,abs(b))*(1+3*abs(b)/(2*n))**2
 k=2*abs(b)/abs(s)
 err=((boundary+k*(r+extra))*(k*vmax).exp()).upper()
 xd=(2*abs(b)*(vmax*err+r+extra)).upper()
 u=sum(a)+box(err);X=-b*b*z/2*sum(der(a))+box(xd)
 if verbose:print('outer',n,'cleared residual',r.str(5),'boundary',boundary.str(5),'Gerr',err.str(5),'Xerr',xd.str(5),flush=True)
 return (u,X),err,r
def jeterror(a,s,e,r):
 # Re[4s/(b f)] >= c, |p|>=0.03 t^2, |f|>=0.65
 assert 4*(s*(1-b).conjugate()/b).real>B('.15') and 4*(s/b).real>B('.15')
 assert abs(b)**2*B('.65')/4>B('.03')
 # bound derivatives of outer solution through order 3 by integration
 # of differentiated residual. |vh^(k)| <= 100 for k<=2.
 d=[e]; fac=4*(N+12)**2/abs(b)+100
 for k in range(3):
  force=r*fac**k+sum(math.comb(k,j)*100*d[k-j] for j in range(k+1))
  force+=sum(math.comb(k+1,j)*2*d[k+2-j] for j in range(2,k+2))
  d.append((abs(b)/(B('.03')*B('.15'))*(B(1)/B('.65'))**k*force).upper())
 # Direct coefficients of scaled W_j and of (s-W)^k give <= 8 times sum
 Jerr=8*sum(d); Jnorm=8*sum(ab(h) for h in [a,der(a),der(der(a)),der(der(der(a)))])
 Csum=sum(poly(list(map(abs,num)),abs(b))/den[0] for i,j,num,den in coeff)
 print('outer jet and source bounds',Jerr.str(6),Jnorm.str(6),Csum.str(6))
 return (Jerr*(2*Jnorm+Jerr)*Csum).upper()
if __name__=='__main__' and 'trial' in sys.argv:
 a=proposal(2,s0,1);uv,e,r=outer(a,2,s0,1);print(uv,jeterror(a,s0,e,r),time.time()-t0);sys.exit()
def horizon(n,s,g0,F=None,Fbound=0,verbose=True):
 # Coefficient recursion in z=1-y from z g''+(1+4s)g'=A g'+B g +F.
 t=Series([0,1]);y=1-t
 A=(4*s*(1/y**2-1)+2*t/y).coeffs()
 D=(4*(2*s*y+4*s*s*(1+y)+vh(n,y))/y**2).coeffs()
 g=[C(g0)];d=[]
 for k0 in range(L):
  rhs=sum((A[k0-j]*d[j]+D[k0-j]*g[j] for j in range(k0)),C(0))+D[0]*g[k0]
  if F is not None:rhs+=F[k0]
  d.append(rhs/(k0+1+4*s));g.append(d[-1]/(k0+1))
 # Bound the tail on a larger disk by l1 at radius rho.
 rho=B('.92' if n==2 else '.87'); q=abs(z)/rho
 Amax=4*abs(s)*(1/(1-rho)**2-1)+2*rho/(1-rho)
 Dmax=4*(2*abs(s)*(1+rho)+4*abs(s)**2*(2+rho)+vh(n,1+rho)*((2*n+3*(1+rho))/(2*n+3*(1-rho)))**2)/(1-rho)**2
 head=sum(abs(x)*rho**k for k,x in enumerate(d))
 gh=sum(abs(x)*rho**k for k,x in enumerate(g))
 margin=L+1-4*abs(s)-Amax-Dmax*rho/(L+1)
 assert margin>0
 tail=((Amax*head+Dmax*gh+Fbound)/margin).upper()
 gnorm=(gh+rho*tail/(L+1)).upper()
 u=sum(c*z**k for k,c in enumerate(g))+box(tail*q**L*rho/(L+1))
 v=sum(c*z**k for k,c in enumerate(d))+box(tail*q**L)
 # G = f^(4s) g, X= d_x G
 H=z**(4*s)
 if verbose:print('inner',n,'margin',margin.str(6),'norm',gnorm.str(6),'tail derivative',(tail*q**L).str(5),'g radius',u.rad().str(4),flush=True)
 return (H*u,H*b*b/2*(4*s*u+z*v)),g,gnorm
def hforce(g,s,norm):
 t=Series([0,1]);y=1-t;h=Series(g);J={0:h}
 def E(a):return -t*a.derivative()-4*s*a
 u=h;w=-E(h)/4
 for k in range(1,4):
  u=s*u+y**2*E(u)/4; J[k]=u; J[-k]=w
  if k<3:w=-((k+1)*t*w+y*E(w))/4
 H=src(y,J)*4/y**2
 # Analytic Wiener norm on .87. Each successive derivative costs at
 # most 1/(.01) between nested .92 -> .91 -> .90 -> .89.
 assert abs(s)<1
 M=norm*200**3
 size=sum(poly(list(map(abs,a)),B('1.87'))/d[0] for _,_,a,d in coeff)
 bound=(4*M*M*size/B('.13')**2).upper()
 print('horizon forcing bound',bound.str(6),'series precision',H.prec)
 assert H.prec>=L
 return H,bound
def det(U,V):return U[0]*V[1]-U[1]*V[0]
def prove():
 assert abs(s0)<B('.4') and abs(s0)>B('.38')
 print('precision',ctx.prec,'outer order',N,'inner',L,flush=True)
 a=proposal(2,s0,1)
 def wr(s,p):
  return det(outer(p,2,s,1,verbose=False)[0],horizon(2,s,1,verbose=False)[0])
 w=wr(s0,a)
 print('W center',w.str(10),flush=True)
 R=B('1e-6'); M=abs(wr(s0+box(R),a)).upper()
 h=B('1e-26'); wh=wr(s0+h,proposal(2,s0+h,1)); slope=(wh-w)/h
 delta=B('1e-45')
 err=M*h/(R*(R-h))+M*delta/(R*(R-delta))
 print('M',M.str(6),'secant',slope.str(8),'slope error',err.str(6),flush=True)
 assert abs(w)/delta+err < abs(slope)
 print('ROUCHE unique simple parent inside',delta.str(6),flush=True)
 s=s0+box(delta)
 U,e,r=outer(a,2,s,1)
 H,g,nm=horizon(2,s,1)
 c=U[0]/H[0];print('parent horizon factor',c.str(30),flush=True)
 assert (U[1]-c*H[1]).contains(0)
 F,Bnd=hforce(g,s,nm)
 H4=horizon(9,2*s,1)[0]; P4=horizon(9,2*s,0,F,Bnd)[0]
 A4=proposal(9,2*s,1)
 U4=outer(A4,9,2*s,1)[0]
 W=det(U4,H4);print('daughter W',W.str(15)); assert abs(W)>0
 T=proposal(9,2*s,0,forcing(a,s0,N))
 P=outer(T,9,2*s,0,forcing(a,s,2*N+48),jeterror(a,s,e,r))[0]
 chi=det([c*c*p-q for p,q in zip(P4,P)],H4)/W
 result=cn()*(chi+sm(s))
 print('chi',chi.str(30),'ratio',result.str(30),'modulus',abs(result).str(28),'rad',result.rad().str(8),flush=True)
 target=C('.153122626964','-.010443911003')
 assert abs(result-target)<B('.4e-12') and result.rad()<B('8.121e-18')
 print('PASS 12 decimal places. wall time',round(time.time()-t0,2),flush=True)
if __name__=='__main__':prove()
