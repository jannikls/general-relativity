if not __debug__: raise SystemExit("Disable optimized Python before verification")
"""Partial fractions and exponential integrals, independent Gaussian regression.
Read only the CSV, the accumulated row arrays and then the claims for comparison.
"""
import csv,json,math,sys
from functools import lru_cache
import mpmath as mp
import numpy as np
from scipy import linalg as la, optimize
from flint import arb,ctx
ctx.threads=1
ctx.prec=256
mp.mp.dps=55
def check(ok,*extra):
 if not ok: raise ArithmeticError(extra)
def read(field):
 a=sorted((int(row['order']),mp.mpf(row['p'])/mp.pi+mp.mpf(row['q'])) for row in csv.DictReader(open('coefficients.csv')) if row['field']==field)
 return [v for n,v in a]
@lru_cache(None)
def kernel(z):
 # Integral of exp(-x)/(x-z) from 0 to infinity on ray arg(x)=0.2.
 jump=0
 if 0<mp.arg(z)<mp.mpf('0.2'):jump=-2j*mp.pi
 return mp.exp(-z)*(mp.e1(-z)+jump)
def law(c,l,m,b,ss):
 coeff=[c[j+1]/mp.factorial(b+j+1) for j in range(l+m+1)]
 p,q=mp.pade(coeff,l,m)
 roots=mp.polyroots(q[::-1],maxsteps=600,extraprec=80)
 frac=[]
 for z in roots:
  residue=mp.polyval(p[::-1],z)/mp.polyval([i*q[i] for i in range(m,0,-1)],z)
  frac.append((z,residue))
  check(abs(mp.arg(z)-mp.mpf('.2'))>1e-8)
 # Exact polynomial part by long division, then integrate rational remainders.
 quotient={}
 for k in range(l,m-1,-1):
  d=p[k]/q[m];quotient[k-m]=d
  for i in range(m+1):p[k-m+i]-=q[i]*d
 values=[]
 for s_ in ss:
  s=mp.mpf(float(s_))
  T=sum(d*mp.factorial(k+b+1)/s**k for k,d in quotient.items())
  for z,res in frac:
   x=z*s
   J=kernel(x)
   for j in range(1,b+2):J=x*J+mp.factorial(j-1)
   T+=res*s*J
  values.append(complex((T/s+c[0])/s))
 return np.array(values)
def generate(field,ss):
 c=read(field);scalar=read('scalar')
 members={};checks={}
 for l,m in [(1,3),(2,2),(3,1),(2,3),(3,2)]:
  for b in (0,1,2,4):
   for split in range(1+int(field=='photon')):
    if split:
     values=law([u+2*v for u,v in zip(c,scalar)],l,m,b,ss)-2*law(scalar,l,m,b,ss)
    else:values=law(c,l,m,b,ss)
    h=values[list(ss).index(9.)]
    ambiguity=abs(h.imag/h.real)
    checks[l,m,b,split]=ambiguity
    if ambiguity<.002:members[l,m,b,split]=values.real
 return members,checks
@lru_cache(None)
def series(p,a):
 # Euler-Maclaurin summation via mpmath including a separate logarithmic sum.
 a=mp.mpf(a)
 z=mp.zeta(p,a)
 logsum=-mp.diff(lambda v:mp.zeta(v,a),p)
 return float(z),float(logsum)
@lru_cache(None)
def mp_project(key,masses):
 raw=np.load(f'data/inputs/rows_{key}.npz')
 idx=[list(raw['S']).index(a) for a in masses]
 s=[mp.mpf(float(a)) for a in masses]
 m=[mp.sqrt(x) for x in s]
 log=[mp.log(x) if x else mp.mpf(0) for x in m]
 X=mp.matrix([[1,x,x*x,x*l,x*x*l] for x,l in zip(s,log)])
 V=mp.qr(X)[0][:,5:]
 check(mp.norm(X.T*V)<mp.mpf('1e-45'))
 R=mp.matrix(raw['A'][:,idx].tolist())
 for i,n in enumerate(raw['nu']):
  cl=mp.mpf(float(n))**2/(2 if key=='s' else 1)+(mp.mpf(1)/3 if key=='p' else 0)
  for j,mu in enumerate(m): R[i,j]+=cl*mu
 def dense(A):return np.array(A.tolist(),float)
 projected={(q,l):dense(mp.matrix([[a**q*(b if l else 1) for a,b in zip(m,log)]])*V).ravel() for q in range(1,14) for l in (False,True)}
 print('mp contrasts',key,len(s),'max absolute A',np.max(abs(raw['A'])),'max preprojection',float(mp.mnorm(R,mp.inf)),'max projected',float(mp.mnorm(R*V,mp.inf)))
 return dense(V),dense(R*V),projected
def model(raw,key,member_s,config):
 s0=raw['S']; idx=np.argsort(s0)
 idx=[j for j in idx if s0[j]<config['max_s'] and (not config['drop'] or s0[j]>0)]
 s=s0[idx];u=s**.5;logs=np.log(np.where(s>0,u,1))
 nu=raw['nu'];np.testing.assert_allclose(np.diff(nu),1)
 first=np.searchsorted(nu,config['first'],side='right')
 stop=np.searchsorted(nu,config['last'],side='right')
 t=nu[first:stop]
 sign=-1 if key=='d' else 1
 common=nu**2*(.5 if key=='s' else 1)+(1/3 if key=='p' else 0)
 obs=raw['A'][:,idx]+common[:,None]*u
 # SVD contrasts in rescaled mass coordinates.
 g=s/20
 basis=np.stack([g**0,g,g*g,g*logs,g*g*logs])
 V=la.null_space(basis,lapack_driver='gesvd')
 check(np.linalg.norm(basis@V)<1.e-12)
 scale=np.sqrt(first+1)
 if 'svd' in sys.argv:
  proj=obs@V
  F={(q,d):(u**q*(logs if d else 1))@V for q in range(1,14) for d in (False,True)}
 else:
  V,proj,F=mp_project(key,tuple(s))
 agg=proj[:first].sum(axis=0)-(F[1,False]/6 if key=='p' else 0)
 Y=np.vstack([agg/scale,proj[first:stop]])
 nb=V.shape[1];light=int(sum(s<config['cut']))
 positions=[list(member_s).index(x) for x in s[light:]]
 X=np.zeros((Y.size,light)); X[:nb]=sign*V[:light].T/scale
 cols=[];powers=[]
 for p in range(config['pm'],1,-1):
  z,dz=series(p,float(t[0]))
  for q in range(1,p+4):
   logarithmic=p%2==1 and q>=6 and q%2==0
   plain=(p%2==0 and q%2==1) or (p%2==1 and config['extra'] and q%2==1 and q<=p)
   if not(logarithmic or plain):continue
   f=F[q,False]
   for logpart in range(1+int(logarithmic)):
    finite=f[None,:]/t[:,None]**p
    correction=z*f
    if logpart:
     correction=z*F[q,True]-dz*f
     finite=F[q,True][None,:]/t[:,None]**p-finite*np.log(t[:,None])
    col=np.vstack([-correction/scale,finite])
    cols.append(col.ravel());powers.append(p)
 D=np.column_stack([X,*cols])
 # Unit-normalize columns once, ridge in the original coefficient units.
 norm=np.linalg.norm(D,axis=0)
 unit=D/norm
 M=len(norm)
 def fit_one(law,hyp):
  y=Y.copy();y[0]-=sign*law[positions]@V[light:]/scale
  # Householder factor of the unregularized design plus data, coefficients
  # re-ordered by physical meaning, then independent updates of prior diagonal.
  core=np.linalg.qr(np.column_stack([unit,y.ravel()]),mode='r')
  def evaluate(v,detail=False):
   sig,A,rho=np.exp(v)
   if not (-33<v[0]<-10 and -32<v[1]<10 and -8<v[2]<3):return 1e30
   sd=norm*np.concatenate([np.repeat(.01,light),A*rho**(np.array(powers)-2)])
   aug=np.zeros((M,M+1));np.fill_diagonal(aug,sig/sd)
   R=np.linalg.qr(np.vstack([core,aug]),mode='r')
   val=(Y.size-M)*v[0]+np.log(np.abs(R.diagonal()[:M])*sd).sum()+.5*(R[M,M]/sig)**2
   if detail:
    beta=la.solve_triangular(R[:M,:M],R[:M,M])/norm
    return 1000*beta[:light],-val
   return val
  if hyp is None:
   guesses=[(2.e-11,.005,2.4),(4.e-10 if key=='p' else 2.e-12,.0015,1.3)]
   options={'fatol':.0003,'xatol':.0006,'maxiter':600}
   best=min([optimize.minimize(evaluate,np.log(g),method='Nelder-Mead',options=options) for g in guesses],key=lambda r:r.fun)
   hyp=best.x
  return *evaluate(hyp,True),hyp
 return fit_one,u[:light]
def hyper(r):return np.log([r[k] for k in ('sigma','amp','rho')])
def audit(key,field):
 raw=np.load(f'data/inputs/rows_{key}.npz')
 ref=json.load(open(f'certificates/fit-{key}.json'))
 ss=ref['law_grid_s']
 members,tests=generate(field,ss)
 labels=[tuple(a) for a in ref['labels']]
 check(set(members)==set(labels))
 maxamb=max(abs(tests[tuple(m['label'])]-m['ambiguity9']) for m in ref['tested'])
 laws=np.stack([members[k] for k in labels])
 diff=np.max(abs(laws-ref['law_members']))
 check(diff<1e-15 and maxamb<1e-10)
 full=np.stack([members[k] for k in labels if sum(k[:2])==5])
 print(field,'tested, accepted, full',len(tests),len(labels),len(full),'max ambiguity delta',maxamb,'max |E-E_ref|',diff,'closest cutoff distance',min(abs(x-.002) for x in tests.values()))
 summary=json.load(open('certificates/summary.json'))['fields'][key]
 for stress in summary['stress']:
  for sx,hw in zip(stress['s'],stress['half_range']):
   u=arb(sx)/20
   value=sum(arb(b)*f for b,f in zip(stress['coefficients'],[1,u,u**2,u*u.log(),u**2*u.log()]))
   check(abs(value)<arb(hw))
   check(abs(np.ptp(laws[:,ss.index(sx)])/2-hw)<1e-16)
 # Re-estimate baseline, withdrawal and all rows using the declared cuts.
 start=8 if key=='p' else 18;end={'s':33.5,'p':20.5,'d':36.5}[key]
 for drop,stop in [(False,end),(True,end),(False,raw['nu'][-1])]:
  cfg=dict(first=start,last=stop,pm=10,extra=True,drop=drop,cut=12,max_s=45)
  run,mu=model(raw,key,ss,cfg)
  if not drop:
   first,ev,v=run(full[0],None)
   med=np.median([run(l,v)[0][0] for l in full])
   refname='baseline' if stop==end else 'all_rows'
   print('independently tuned',refname,'in 1e-3',med,'difference',med-summary[refname],'hyper',np.exp(v),'logev',ev)
   if refname=='baseline': check(abs(med-summary['reference'])<dict(s=.001,d=.005,p=.05)[key])
   if refname=='all_rows' and key=='p':check(med>-14.1)
  if stop==end:
   val,ev,v=run(full[-1],None)
   if not drop:joint=val[1:]
   else:
    shifts=100*(val/joint-1)
    j=abs(shifts).argmax()
    print('independently tuned worst withdrawal',mu[j],joint[j],val[j],shifts[j])
    if key=='p':check(mu[j]==1.7 and 8<shifts[j]<9)
 # At the reported hyperparameters compare every light coefficient and evidence.
 deviations=[];evidence=[];report=[]
 for i,rec in enumerate(ref['fits']):
  run,mu=model(raw,key,ss,rec)
  points=[]
  for law,member in zip(full,rec['members'],strict=True):
   vals,ev,_=run(law,hyper(member))
   deviations.append(max(abs(vals-member['E_1e3'])))
   evidence.append(abs(ev-member['log_evidence']))
   points.append(vals[0])
  print('grid',i,'median 1e-3',np.median(points),'max delta at fixed hyperparameters',max(deviations[-len(full):]))
  report.append(points)
  if 'retuned_last' in rec:
   check(np.allclose(mu,np.sqrt(rec['light_s'])))
   fixed=run(full[-1],hyper(rec['retuned_last']))[0]
   if rec['drop']:
    shift=100*(fixed/fixedjoint-1)
    print('fixed worst removal',mu[np.argmax(abs(shift))],max(abs(shift)))
    print('vs stock removal',summary['max_shift_pct'])
   else:fixedjoint=fixed[1:]
 print('all fixed settings max light error (1e-3)',max(deviations),'max logev delta',max(evidence),'compared',len(deviations))
 print('preferred range 1e-3',np.percentile(np.array(report)[[0,1,2,3,6,7]+([] if key=='p' else [8])],[0,100]))
 print('halfwidth %',100*dict(s=.001,d=.005,p=.05)[key]/abs(summary['reference']))
 print('vs stock baseline and all rows',summary['baseline'],summary['all_rows'])
for k,f in zip('sdp',['scalar','weyl','photon']):
 if len(sys.argv)==1 or k in sys.argv[1]:audit(k,f)
