if not __debug__: raise SystemExit("Disable optimized Python before verification")
"""Independent bulk geometry, amplitude and stress checks. Run only on a numerical host."""
import contextlib,io
import sympy as s
import json,csv,re,statistics as st
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
from flint import arb,ctx,fmpq
from reconstruct import fourier
def require(b,*why):
 if not b: raise ArithmeticError(why)
with contextlib.redirect_stdout(io.StringIO()):
 from shifted import X,H,G,metric,omega,eta,dual,co,r,y
# Flatten curvature [d_i+A_i,d_j+A_j] back to coordinate basis
A=[eta*w for w in omega]
R={}
for i in range(4):
 for j in range(4):
  if i>=j:continue
  t=(A[j].diff(X[i])-A[i].diff(X[j])+A[i]*A[j]-A[j]*A[i]).applyfunc(s.cancel)
  R[i,j]=(dual*t*co).applyfunc(s.cancel)
  R[j,i]=-R[i,j]
for a in range(4):
 for b in range(4):
  require(s.cancel(sum(R[i,b][i,a] for i in range(4) if i!=b))==0,a,b)
print('16 Ricci components vanish in the new frame')
# Kretschmann contraction via pair-index matrix and check the factor in the cubic.
from itertools import combinations
basis=list(combinations(range(4),2))
P=s.Matrix(6,6,lambda a,b:s.cancel((R[basis[b]]*G/H)[basis[a]]))
def sym(i,j=0):return ((r-y)**(-i)*(r+y)**(-j)+(r+y)**(-i)*(r-y)**(-j))/2
P2=(P**2).applyfunc(s.cancel)
require(s.cancel(4*s.trace(P2)-48*sym(6))==0)
require(s.cancel(8*s.trace(P*P2)-96*sym(9))==0)
print('quadratic and cubic curvature contractions 48,96 OK')
def box(f):
 return s.cancel((s.diff((r-1)**2*f.diff(r),r)-s.diff((1+y*y)*f.diff(y),y))/H)
d=json.load(open('certificates/density-alpha.json'))
b6=box(sym(6));b9=box(sym(9));b66=box(b6)
for i in range(3):
 f=sum(s.Rational(a[2+i])*sym(*a[:2]) for a in d['6']['terms'])
 g=sum(s.Rational(a[2+i])*sym(*a[:2]) for a in d['8']['terms'])
 require(s.cancel(f-([2,8,8][i]*sym(9)/315+s.Rational(['3/70','-38/105','-2/21'][i])*b6))==0)
 require(s.cancel(g-([8,132,-58][i]*sym(6,6)/175+[4,16,16][i]*sym(12)/105+
   s.Rational(['2/1575','-2/1575','1/525'][i])*b9+s.Rational(['2/525','-29/1050','-13/2100'][i])*b66))==0)
print('all six local A3,A4 identities hold in Q(r,y), including divergences')
pairs={(int(l['order']),l['field']):(Q(l['p']),Q(l['q'])) for l in csv.DictReader(open('coefficients.csv'))}
def I(i,j):
 a,b=fourier(i,j);require(b==0);return Q(str(a))
require((I(9,0),I(12,0),I(6,6))==(Q(-1,168),Q(1,720),Q(5,48)))
# Direct conversion to Reall-Santos eq. 1.5a with the half-dual.
for k,x,z,w in [('scalar',1,0,0),('weyl',-2,1,0),('photon',2,-4,1)]:
 T=Q(32*x,5040)
 M=288*(Q(x,6300)+Q(z,1120)+Q(w,180))
 U=Q(288*x,7560)
 c6=T/96/2/14
 a=(M+U)/2304;b=(M-U)/2304
 c8=-(76*a+74*b)/10
 require((c6,0)==pairs[6,k] and (c8,0)==pairs[8,k])
 require(c6==-T*I(9,0)/16 and c8==-(M*I(6,6)+U*I(12,0))/16)
 print('amplitude and Kerr response',k,c6,c8,'ratio',c8/c6,'first two zero or none',float(-c8/c6)**.5 if c8/c6<0 else None)
ctx.prec=256
rounded=Path("data/rounded.txt").read_text()
errs=[]
for l in rounded.splitlines():
 if not re.match(r'^\| c[₆₈₁]',l):continue
 n=6+2*(len(errs)//3)
 for k,x in zip(['scalar','weyl','photon'],l.split('|')[2:5]):
  t=Decimal(x.strip().replace('×10','e').translate(str.maketrans('−⁻⁰¹²³⁴⁵⁶⁷⁸⁹','--0123456789')))
  p,q=pairs[n,k]
  err=abs(arb(fmpq(str(p)))/arb.pi()+arb(fmpq(str(q-Q(t)))))*arb(10)**(-t.as_tuple().exponent)
  require(err<arb('0.5'))
  errs.append(float(err))
print(len(errs),'rounded decimals, largest error in ULP',max(errs))
rec=json.load(open('certificates/reconciliation.json'))
require(len(errs)==21 and max(abs(a-b['last_place_error']) for a,b in zip(errs,rec['note_roundoff']))<1e-7)
summ=json.load(open('certificates/summary.json'))
for key in 'sdp':
 F=summ['fields'][key]
 fit=json.load(open('certificates/fit-'+key+'.json'))
 out=[st.median(r['E_1e3'][0] for r in c['members']) for c in fit['fits']]
 require(out[0]==F['baseline'] and out[11]==F['all_rows'])
 a=fit['fits'][0]['retuned_last']['E_1e3'][1:]
 b=fit['fits'][10]['retuned_last']['E_1e3']
 require(len(a)==len(b))
 shift=[100*(v/u-1) for u,v in zip(a,b)]
 require(max(map(abs,shift))==F['max_shift_pct'])
 print(key,'stock',out[0],out[11],'worst withdrawal %',max(map(abs,shift)))
 if key=='p':
  i=max(range(len(shift)),key=lambda i:abs(shift[i]))
  require(fit['fits'][10]['light_s'][i]==1.7**2 and abs(out[11]+14.15)>.05)
  print('photon mu=1.7',a[i],b[i],shift[i])
 # Reconcile the archived and replayed three-model grids with the corresponding records.
 for folder,dct in [('logs',rec['archived_model_replay'][key]),('data/archive',F['archive'])]:
  vals={j:[] for j in 'ABC'}
  for line in Path(folder+'/z1_'+key+'.txt').read_text().splitlines():
   vals[line.split()[1]].append(float(re.search(r'kappa ([-.0-9]+)',line)[1]))
  span=lambda v:max(v)-min(v)
  reduction=span(vals['A'])/span(vals['C'])
  sel=span(vals['A'])/span([v for v in vals['C'] if key!='p' or v>-14.27])
  require(all(len(l)==12 for l in vals.values()) and abs(reduction-dct.get('all_factor',dct.get('reduction')))<1e-10)
  require(abs(sel-dct.get('reduction_factor',dct.get('reduction_selected')))<1e-10)
  print(key,folder,'all,selected shrinkage',reduction,sel)
v=Q('-0.01415')+3*Q('-0.002034');width=Q('.00005')+3*Q('.000005')
print('matter',float(v),'conditional half-width',float(width))
j=s.Symbol('j')
offset=-j**2*(2*j**2-1)/48
extra=j**2*(j**2-s.Rational(1,4))*(j**2-1)
require([extra.subs(j,z) for z in [0,s.Rational(1,2),1,2]]==[0,0,0,45])
print('spin offset at 2',offset.subs(j,2),'invisible term response',extra.subs(j,2))
print('two conditional extrapolations',-1.0075+7/12,-.864+41/96)
