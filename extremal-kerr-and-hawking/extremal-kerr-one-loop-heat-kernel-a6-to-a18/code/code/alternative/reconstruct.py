if not __debug__: raise SystemExit("Disable optimized Python before verification")
"""Independent solve in elementary symmetric polynomials; exact Fourier integration."""
from flint import fmpq as Q, fmpq_mat as Matrix, ctx, arb, acb, fmpz
from functools import lru_cache
import sys,math,re,json,random,csv
from pathlib import Path
from collections import defaultdict, Counter
ctx.threads=1
def require(cond,*detail):
 if not cond: raise ArithmeticError(detail)
def inputs(files):
 rows={}
 for f in files:
  for line in Path(f).read_text().splitlines():
   nums=line.split()
   require(len(nums)==32,f,len(nums))
   pt=tuple(map(int,nums[:2]))
   a=tuple(map(Q,nums[2:]))
   require(pt not in rows or a==rows[pt],pt)
   rows[pt]=a
 return rows
@lru_cache(None)
def fourier(i,j):
 # Coefficient in (cos^m-sin^m) cos(d phi) at frequency m-2r +/- d.
 m=i+j-4
 real=Q(0);pi=Q(0)
 for r in range(m+1):
  z=Q(math.comb(m,r),m*2**m)
  phase=(-m+2*r)%4
  re=z*(1-[1,0,-1,0][phase]); im=-z*[0,1,0,-1][phase]
  for d in [i-j,j-i]:
   freq=m-2*r+d
   require(freq%2==0)
   if not freq: pi+=re/4
   else:
    t=freq//2%4
    real+=(re*[0,1,0,-1][t]+im*([1,0,-1,0][t]-1))/freq
 return real,pi
def fit(n,keys,data):
 # e1=(1/u+1/v), e2=1/(uv). Change back to the real-part basis only at the end.
 deg=4*n-2
 terms=[(a,b) for b in range(deg//2+1) for a in range(deg+1-2*b) if a+2*b>=2*n+2]
 def system(pts):
  mat=[];val=[]
  for r,y in pts:
   h=r*r-y*y
   mat.append([(2*r)**a*h**(deg-a-b) for a,b in terms])
   val.append([data[r,y][k+n]*h**deg for k in (0,10,20)])
  return Matrix(mat),Matrix(val)
 size=len(terms)
 for attempt in range(10):
  random.Random(n*100+attempt).shuffle(keys)
  mat,val=system(keys[:size])
  try:
   sol=mat.solve(val,algorithm="dixon")
  except (ZeroDivisionError,ValueError):continue
  break
 else:raise ArithmeticError('singular')
 require(mat*sol==val)
 for group in [keys[size:],list(data.keys()-set(keys))]:
  if group:
   A,b=system(group);require(A*sol==b,n)
 expanded=defaultdict(lambda:[Q(0)]*3)
 for row,(a,b) in enumerate(terms):
  for j in range(a+1):
   pair=tuple(sorted((b+j,a+b-j),reverse=True))
   for k in range(3):expanded[pair][k]+=math.comb(a,j)*sol[row,k]
 density={key:tuple(v) for key,v in expanded.items() if any(v)}
 print('order',2*n,'rank',size,'independent residual rows',len(keys)-size,'other rows',len(data)-len(keys),'support',len(density),'top',max(map(sum,density)),flush=True)
 return density
def field(t,key):
 s,v,d=t
 return dict(scalar=s,weyl=-d/2,photon=v-2*s)[key]
def integrate(D,n,key):
 return tuple(-Q(math.factorial(n-3),16)*sum(field(v,key)*fourier(*ij)[b] for ij,v in D.items()) for b in range(2))
def formal(D,n,key,pair,text):
 tkeys=sorted(D,key=lambda ij:(sum(ij),ij[1]))
 for i,suf in enumerate('pq'):
  line=text[key+'_'+str(2*n)+'_'+suf]
  parsed=re.fullmatch(r'\((-?\d+) : ℤ\) \* \((.*)\) \* (\d+) = \((-?\d+)\) \* 16 \* (\d+) \* (\d+) := by decide \+kernel',line)
  require(parsed is not None,key,n)
  mul,body,den,num,A,B=parsed.groups()
  require(int(mul)==-math.factorial(n-3) and Q(int(num),int(den))==pair[i])
  factors=[] if body=='0' else [tuple(map(int,re.fullmatch(r'\((-?\d+)\) \* \((-?\d+)\)',term).groups())) for term in body.split(' + ')]
  expected=[(field(D[ab],key),fourier(*ab)[i]) for ab in tkeys]
  require([(Q(x,int(A)),Q(y,int(B))) for x,y in factors]==[(x,y) for x,y in expected if x*y],key,n,suf)
 sign=text[key+'_'+str(2*n)+'_sign']
 p,q=pair
 require(sign==f'({p} : ℝ) / Real.pi + ({q}) '+('>' if arb(p)/arb.pi()+arb(q)>0 else '<')+' 0 := by')
def direct(i,j):
 # acb integration of meromorphic functions along real t=x/r. Use integer powers only.
 m=i+j-4
 def integrand(t,analytic):
  u=1+acb(0,1)*t; v=1-acb(0,1)*t
  return (1-t**m)*(u**(1-i)*v**(1-j)+v**(1-i)*u**(1-j))/m
 z=acb.integral(integrand,0,1)
 a,b=fourier(i,j)
 require(z.is_finite() and z.imag.contains(0) and z.real.overlaps(arb(a)+arb(b)*arb.pi()),i,j,z)
 return z.real
def main():
 archived=inputs(Path('data/samples').glob('*.txt'));require(len(archived)==668)
 new=inputs(sys.argv[1:]); require(not new.keys()&archived.keys())
 require(not new or len(new)==224)
 data={**new,**archived}
 for (r,y),v in data.items():
  R2=24*(Q(1,(r+y)**6)+Q(1,(r-y)**6))
  require(v[::10]==(1,4,4) and not any(v[1::10]))
  require(v[2::10]==(R2/180,-11*R2/180,-7*R2/360))
 print('new rows',len(new),'original distinct',len(archived),'low orders A0-2 OK')
 result={n:fit(n,sorted(new or archived),data) for n in range(3,10)}
 fields=['scalar','weyl','photon']
 exact={(n,k):integrate(D,n,k) for k in fields for n,D in result.items()}
 for key,v in exact.items(): print(key,*v)
 require(exact[3,'weyl']==tuple(-2*x for x in exact[3,'scalar']))
 for k,want in zip(fields,[Q(-637,5),Q(9079,40),Q(-9149,10)]):
  a,b=exact[3,k],exact[4,k]
  require(a[1]==b[1]==0 and b[0]/a[0]==want)
  print(k,'ratio',want)
 require(exact[3,'weyl'][0]<0 and exact[4,'weyl'][0]<0)
 # Read published claims after reconstruction.
 ctx.prec=768
 rows=list(csv.DictReader(open('coefficients.csv')))
 require(len(rows)==len(exact)==21)
 published={(int(r['order'])//2,r['field']):r for r in rows}
 assertions=dict(re.findall('^theorem (\\w+) : (.*)$',Path('lean/Series.lean').read_text(),re.M))
 require(len(assertions)==63)
 primes=set()
 for (n,k),(p,q) in exact.items():
  r=published[n,k]
  require(int(r['order'])==2*n and int(r['power_of_inverse_mass'])==2*n-4)
  require((p,q)==(Q(r['p']),Q(r['q'])) and arb(r['p_over_pi_plus_q']).contains(arb(p)/arb.pi()+arb(q)))
  for v in (p,q):primes.update(int(m) for m,e in v.q.factor())
  formal(result[n],n,k,(p,q),assertions)
 require(max(primes)<=23)
 print('21 CSV pairs and decimal enclosures, 42 full Lean sums and 21 sign statements verified; denominator primes',sorted(primes))
 keys=set().union(*result.values())
 require(len(keys)==214)
 raw={}
 for n,D in result.items():
  for b in range(3):
   raw[n,b]=tuple(sum(v[b]*fourier(*ij)[z] for ij,v in D.items()) for z in range(2))
 count=0
 for file in Path('data/archive').glob('ext_*.json'):
  record=json.loads(file.read_text()); prime=int(record.pop('P'));require(fmpz(prime).is_prime())
  for label,values in record.items():
   t=raw[tuple(map(int,label.split('_')))]
   require(len(values)==2)
   for a,o in zip(t,values):
    require(int(a.p)*pow(int(a.q),-1,prime)%prime==int(o)%prime)
    count+=1
 require(count==348)
 print(count,'residues')
 for f in Path('certificates').glob('density-*.json'):
  cert=json.loads(f.read_text())
  for n,D in result.items():
   terms=cert[str(2*n)]['terms'];require(len(terms)==len(D))
   require({(a,b):tuple(map(Q,x)) for a,b,*x in terms}=={ij:v+fourier(*ij) for ij,v in D.items()})
  print('density and moments match',f)
 for bits in (256,512):
  ctx.prec=bits
  balls={p:direct(*p) for p in sorted(keys)}
  for path in Path('certificates').glob('arb-*.json'):
   r=json.loads(path.read_text())
   rec=next(z for z in r['checks'] if z['bits']==bits)
   for (i,j),z in balls.items():require(z.overlaps(arb(rec['angular_balls'][f'{i},{j}'])))
  acc=[]
  for (n,k),(p,q) in exact.items():
   E=-sum(balls[ij]*arb(field(v,k)) for ij,v in result[n].items())*math.factorial(n-3)/(16*arb.pi())
   require(E.overlaps(arb(p)/arb.pi()+arb(q)) and E.rel_accuracy_bits()>=bits-90)
   acc.append(E.rel_accuracy_bits())
  print(bits,'bits direct rational-path Acb',len(balls),'moments; min absolute bits',int(-math.log2(max(float(z.rad()) for z in balls.values()))),'21 energies min relative bits',min(acc),flush=True)
if __name__=='__main__':main()
if __name__=='__main__':
 def pairs(path):
  rows=list(csv.DictReader(open(path)))
  require(len(rows)==21)
  return {(r['field'],r['order'],r['power_of_inverse_mass'],r['p'],r['q']) for r in rows}
 require(pairs('coefficients.csv')==pairs('data/alternative/pairs.csv'))
