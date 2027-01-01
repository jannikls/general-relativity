from flint import arb as B,ctx,fmpq
import sys,json
ctx.prec=int(sys.argv[1])
rows=json.load(open('data/coeff.json'))['scaled']
def poly(a,y):
 u=B(0)
 for v in reversed(a):u=u*y+v
 return u
for N in [512,4096]:
 total=B(0)
 for i,j,n,d in rows:
  mx=B(0)
  for k in range(N):
   t=B(fmpq(2*k+1,2*N),fmpq(1,2*N)); u=abs(poly(n,t)/poly(d,t))
   assert u.is_finite()
   mx=mx.max(u.upper())
  total+=mx
  if N==4096:print(i,j,mx.str(12))
 print('subdivisions',N,'sum',total.str(14))
 assert total<B('27.235')
print('scaled C',total.str(12),'raw jet bound at r<=3',(total*B('1.5')**6).str(12))
# Kerr nonextremal indicial tests, no Kerr source assumed
for av,wv in [('0','.373671684418'),('.01','.373671684418'),('.1','.373671684418'),('.2','.373671684418'),('.69','.528221')]:
 a=B(av);w=B(wv);d=(1-a*a).sqrt(); rp=1+d;om=a/(2*rp);kap=d/(2*rp);k=w-2*om
 assert k>0 and (2*k-(2*w-4*om)).contains(0)
 reflect=(-B.pi()*k/kap).exp()
 print('a',av,'k',k.str(14),'kappa',kap.str(14),'|R2|',reflect.str(14),'|R4|', (reflect**2).str(14))
 for n in [10,20,40]:
  eps=B(10)**(-n);dx0=rp*eps; dx1=B(1)
  # x'=1+2r+/(r+-r-)/(r-r+)-2r-/(r+-r-)/(r-r-)
  length=(dx1-dx0)+rp/d*(dx1/dx0).log()-(1-d)/d*((dx1+2*d)/(dx0+2*d)).log()
  print(n,'length',length.str(12),'weighted integral',(dx1-dx0).str(46))
  assert 0<dx1-dx0<1
print('gain per circuit',(B(1)+B('.00235')).sqrt().str(12),'e-fold',(2/B('1.00235').log()).str(12))
