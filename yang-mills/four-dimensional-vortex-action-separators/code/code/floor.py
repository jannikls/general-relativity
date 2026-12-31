"""Directed Arb tests for the analytic envelopes in N4_FLOOR_CERT.md."""
import sys,platform,flint
from flint import ctx,arb,acb,acb_mat
ctx.prec=int(sys.argv[1])
assert ctx.prec in (256,512)
pi=arb.pi()
print(platform.node(),flint.__version__,ctx.prec,flush=True)
def show(label,*z):
 print(label,*[x.str(15) if isinstance(x,arb) else x for x in z])
def check(n):
 two=n==2; N=5-n; L=1+arb(N).log()
 R=arb(n)/2; m=4 if two else 7
 c=m+arb(1)/N; cf=arb('1.85' if two else '7')
 S=arb('10.044' if two else '4.445')
 A=arb(11 if two else 5)
 C=arb(625000 if two else 14500000)
 a=arb('0.00059' if two else '0.00034')
 Ce=arb('15.4' if two else '68')
 K=arb('28' if two else '36.4')
 assert (40*a/L/m**2).sqrt()<arb('.03')
 # twister alignment, tent and projection
 if two:
  x=(1-arb('.03')**2/4).sqrt().sqrt()
  assert 1/(1+x+x*x+x**3)<arb('.26')
  align=arb('.26')
 else:
  assert 2/(arb(3).sqrt()*(1-arb('.03')))**2<arb('.72')
  align=arb('2.72')
 diameter=(1+(2*align).sqrt())*arb('.03')*arb(n).sqrt()
 assert 1-diameter**2/2>arb('.98')
 assert (align.sqrt()+(arb(2)/3).sqrt())**2/arb('.98')**2<cf
 assert 1/(2*13**2*(pi/26).sin()**2)<arb('.204')
 P=arb('.250002' if two else '.222224')*pi/2*(3+(4*R*R*N*N+arb(1)/6).log())/L
 T=arb('.264' if two else '.241')/L
 w=20 if two else 22
 b=2*n/arb('.95')/(m-n)**2
 k1=b*(P+2*T*(1+w))*arb('.204')*c*c
 k2=b*((2+arb(1)/w)*P+2*T)*(cf+arb('.408')*c*c)
 show('cross K',n,k1,k2)
 assert k1<K and k2<K
 B=(S.sqrt()+a.sqrt()*(K.sqrt()+1/L.sqrt()))**2
 assert B<A
 bump=4*(2*A*6*c*c).sqrt()/100000+8*6*c*c/10**10
 dim=4 if two else 18
 loss=4*c*c*dim*(arb(300000).log()+2*(L-1))/L/C
 show('trial, ball, Haar, exponent',B,bump,loss,B+bump+loss)
 assert B+bump+loss<A-arb('.001')
 # ratio z(beta/5)/z(6beta) per three links
 ent=3*((arb('1.5') if two else 4)*arb(30 if two else 270).log()-arb('.99').log())
 assert ent<Ce
 surplus=4*C*a/5-Ce*c*c
 assert surplus>5 and Ce*((c+arb('.0001'))**2-c*c)<1
 show('entropy, surplus',ent,surplus)
 assert 3*arb(10)**8/C>20
 assert (arb(1024)*10001**4).log()+2<C/1000
 assert 12*8*10001**2<C**3
 print('PASS SU',n)
def old():
 # Note B's original numerical constants at the worst N=2, with a global majorant for Ce.
 for C,e1,e2,ex in [('3.6e8','1','.005','11'),('5.6e9','.26','.002','10.25')]:
  A,u,v,ex=map(arb,(C,e1,e2,ex))
  l=1+arb(2).log(); b=A*16*l; S=arb('9.98')
  # floor(3.8N)/N >= 3.5, attained at N=2
  J=pi/2*(3+(1+arb('6.4')**2).log())
  K=2*(arb('7.5')/arb('3.5'))**2*(4*arb('1.029')**2*J+8*arb('.6175'))
  th=u/(2*S); eta=u*th/(2*(1+th)*(1+K.sqrt())**2)
  Ce=arb('4.5')*arb(12).log()+arb('.75')*(arb('1.5')*(b/2).log()+arb('.23'))+arb('.00001')
  p=6*arb('7.5')**2*16
  r=v/(arb('8.01')*(2*(S+u)*p).sqrt())
  ratio=b*eta/(16*Ce*49*16)
  assert ratio>1 and eta<arb('.0001')
  assert 4*arb('7.5')**2*16*(6/r**3).log()<v*b
  assert 8*r*r*p<v/2 and 4*r*(2*(S+u)*p).sqrt()<v/2
  k=4*((S+2)/eta).sqrt()+1
  assert (16*k*k).log()<(2-u-2*v)*b
  assert S+u+2*v+(4*k**4*49).log()/b<ex
  show('Note B threshold check, quiet margin, action before k',C,ratio,S+u+2*v)
def transplant(n):
 # Clock/shift flat quadruple, noncommuting deterministic perturbations.
 I=acb_mat([[int(i==j) for j in range(n)] for i in range(n)])
 z=acb(0,2*pi/n).exp()
 P=acb_mat([[int(j==(i+1)%n) for j in range(n)] for i in range(n)])
 Q=acb_mat([[z**i if i==j else 0 for j in range(n)] for i in range(n)])
 def adj(a):return acb_mat([[a[j,i].conjugate() for j in range(n)] for i in range(n)])
 def rot(t,i,j):
  X=I*acb(1); X[i,i]=X[j,j]=t.cos();X[i,j]=t.sin();X[j,i]=-t.sin()
  return X
 def dist(a,b=I):return (sum(abs((a-b)[i,j])**2 for i in range(n) for j in range(n))/n).sqrt()
 def loop(v):return adj(v[2])*adj(v[3])*v[0]*v[1]
 b=[P,Q,P,Q]; assert all((loop(b)*z.conjugate()-I)[i,j].contains(0) for i in range(n) for j in range(n))
 def mv(v,u):return [a*x for a,x in zip(v,u)]
 for k in range(1,33):
  u=[rot(arb(k+j)/230,0,1)*acb_mat([[acb(0,arb((1 if i==0 else -1 if i==1 else 0)*(j+1))/24).exp() if i==l else 0 for l in range(n)] for i in range(n)]) for j in range(4)]
  v=mv(b,[rot(arb(k+3*j)/48,0,n-1) for j in range(4)])
  lhs=dist(loop(mv(v,u)))
  rhs=dist(loop(v))+dist(loop(mv(b,u))*z.conjugate())+arb(2*n).sqrt()*(dist(v[2],b[2])*dist(u[3])+dist(v[1],b[1])*dist(u[0]))
  assert lhs<rhs
 print('PASS 32 transplant tests',n)
old()
for n in (2,3):check(n);transplant(n)
# Frozen frame moment and contour count, distinct from measurement parameters.
assert (arb('.0192')).exp()+(arb(96+192)-1600+arb('.32')).exp()*arb(10)**15*6<arb('1.021')
assert arb(80).log()+4*arb('1.021').log()<arb('4.5')
print('PASS contours')
