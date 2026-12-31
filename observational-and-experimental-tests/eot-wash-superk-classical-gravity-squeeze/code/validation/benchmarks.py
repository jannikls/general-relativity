"""Recompute tabulated quantities and check typeset numerical strings.
Run at archive root with a matching manuscript PDF as the only argument.
"""
from pathlib import Path
import math,csv,sys,re,subprocess
from collections import Counter
import numpy as np
from scipy.special import gammainccinv
from scipy.stats import beta
def extract(*args):
 return subprocess.check_output(['pdftotext',*args,sys.argv[1],'-']).decode().split('\f')[:-1]
pages=extract('-layout')
digits=lambda p:Counter(re.findall(r'\d',p))
assert len(pages)==29
for mode in [[],['-raw']]:
 other=extract(*mode)
 assert all(digits(a)==digits(b) for a,b in zip(pages,other,strict=True))
tokens=[re.findall(r'\d+(?:\.\d+)?',p) for p in pages]
ledger=list(csv.DictReader(open('validation/numbers.tsv'),delimiter='\t'))
assert [(int(r['page']),r['token']) for r in ledger]==[(i,t) for i,ts in enumerate(tokens,1) for t in ts]
print('Ordered numeric tokens',len(ledger),'digits',sum(sum(digits(p).values()) for p in pages))
def read(p):return list(csv.DictReader(open(p)))
def log(n):return Path('logs',n+'.txt').read_text()
def num(t):return [float(s) for s in re.findall(r'[-+]?\d+(?:\.\d+)?(?:e[+-]?\d+)?',t)]
checks=0
def present(i,x,n=None):
 global checks
 v=str(x) if n is None else format(abs(x),f'.{n}f')
 assert v in tokens[i-1],(i,x,v)
 checks+=1
def values(i,a,n):
 for x in a:present(i,x,n)
runs=read('data/torque.csv')
assert len(runs)==len(set(r['id'] for r in runs))==95 and sum(r['id'].startswith('kun') for r in runs)==10
for v in list(runs[0].values())[1:]:present(3,v)
gap=[float(r['offset_um']) for r in read('data/fig5a.csv')]
assert len(gap)==27
values(3,[np.median(gap),np.median(abs(np.array(gap)-np.median(gap)))],5)
p=log('profile')
roots={k:num(line.split('[')[1]) for k in 'GEYK' for line in p.splitlines() if line.startswith(k+' crossings')}
b=roots['G'][2]
other=float(re.search(r"Newton .*?float64\(([\d.]+)\)",log('balance')).group(1))
present(1,other,6);present(7,other,9);present(1,b,6)
for k in 'GEY':
 assert abs(roots[k][2]-float(re.search(k+r' score 3.84 (\S+)',log('balance')).group(1)))<1e-6
for v in roots.values():values(9,[v[0],v[2],v[4]],3)
f=read('results/profiles.csv')[0]
pull=np.array([float(r['model_minus_data_pull']) for r in read('results/newton.csv')]).reshape(3,-1)
values(7,(pull**2).sum(1),2)
q=float(f['chi2']);present(7,q,9)
values(7,[np.sum(pull**2),q-np.sum(pull**2)],6)
values(7,[3.9+1.4*float(f['z']),.2+.4*float(f['e'])],3)
present(7,1+.005*float(f['g']),5)
values(7,[35*float(f['o'+str(i)]) for i in range(1,5)],1)
present(8,roots['G'][3],5)
for line in p.splitlines():
 if line.startswith('variation'):values(9,[float(line.split()[3]),float(line.split()[-1])],2)
 if line.startswith('G Asimov'):present(9,float(line.split()[-1]),4)
 if line.startswith('Yukawa alpha'):
  a=num(line);present(10,int(a[0]))
  precision={20:[2,2,1,2],28:[3,3,2,2],40:[3,3,3,3],100:[5,5,3,4],2000:[5,5,5,5]}
  for v,places in zip(a[1:],precision[int(a[0])],strict=True):present(10,v,places)
for line in log('likelihood').splitlines():
 v=num(line.split('[')[1]);values(9,([v[1]] if 'True' in line else v[:2]),3)
 if line.startswith('G '):present(8,float(line.split()[4]),5)
toys=read('results/toys.csv')
assert len(toys)==97 and sum(int(z['calls']) for z in toys)==24832000 and sum(int(z['slow']) for z in toys)==1741
blocks={(z['kernel'],z['R_um']) for z in toys}
assert len(blocks)==48 and len(blocks)*128000==6144000
def ci(h,j,n):
 return beta.ppf(.0125,j,n-j+1)/beta.ppf(.9875,h+1,n-h),beta.ppf(.9875,j+1,n-j)/beta.ppf(.0125,h,n-h+1)
def crossing(points):
 for (a,y),(b,z) in zip(points,points[1:]):
  if y>=.05>z:return a+(b-a)*(.05-y)/(z-y)
 raise ValueError('unbracketed')
for k in 'GEY':
 for m in ['all','normalized']:
  xy=[];sig=[]
  for t in toys:
   if (t['kernel'],t['aux'])!=(k,m):continue
   r,h,j,n=[int(t[x]) for x in ['R_um','kNewton','kR','n_each']]
   xy.append((r,j/h));sig.append((r,j/n))
  if k=='G':
   u,v=dict(xy)[39],dict(xy)[40]
   present(12,39+math.log(u/.05)/math.log(u/v),5)
  if k=='G' or m=='normalized':present(12,crossing(xy),5)
  if m=='normalized':present(12,crossing(sig),2)
for t in toys:
 if t['kernel']!='G':continue
 r,h,j,n,g=[int(t[x]) for x in ['R_um','kNewton','kR','n_each','slow']]
 if r==37 or (t['aux']=='normalized' and r in [39,40]):
  present(11,h);present(11,j);values(11,[j/h,*ci(h,j,n)],5)
  if r==37 and t['aux']!='normalized':values(11,[(j-g)/(h+g),(j+g)/(h-g)],5)
  if r==37 and t['aux']=='normalized':present(11,j/n,8)
h0=j0=n0=ns=flags=0
for name in ['independent-toys','fine']:
 xy=[]
 for line in log(name).splitlines():
  if not line.startswith('test '):continue
  t=line.split();r=float(t[1]);n,h,j,g=[int(t[i]) for i in [3,5,7,11]]
  for v in (t[1],n,h,j):present(13,v)
  present(13,j/h,5);xy.append((r,j/h));flags+=g;ns+=2*n
  if r==39.4:h0+=h;j0+=j;n0+=n
 present(12,crossing(xy),3)
assert flags==43 and ns==5120000
present(12,h0);present(12,j0);values(12,[j0/h0,*ci(h0,j0,n0)],5)
a=read('data/angles.csv'); counts=np.histogram([int(t['deg']) for t in a],[20,38,50,78,90],weights=[int(t['n']) for t in a])[0]
assert list(counts)==[47,245,35,50] and sum(counts)==377
for n in counts:present(14,n)
eff=read('data/efficiency.csv')
for t in eff[4:]:present(15,t['y']);present(15,(float(t['y'])-227)/1814,3)
for t in read('results/xcom.csv'):
 if float(t['MeV']) in [20,40,80]:values(15,[float(t['XCOM_pair_fraction']),float(t['model'])],3)
D=6.67430e-11*1.054571817e-34/(4*math.sqrt(math.pi));A=3*1.054571817e-34**2/(4*(4*math.pi)**1.5)
x=.75*(4*math.pi*6.67430e-11)**2/3.3e-67/299792458**3
Y=1.1193261333927746e-22
for n in [376,377]:
 u=gammainccinv(n+1,.05);cap=D*1.05*u/Y
 values(16,[u,1.05*u,(Y/(1.05*u))**(1/3)*1e9],5);present(16,cap*1e21,6)
 rows=[r for r in read('results/lower.csv') if int(r['N'])==n]
 for r,w in zip(rows,[5,4,4]):present(20,float(r['SK_white_nm']),w)
lower=(A*x/cap)**.2*1e6
tied=float(rows[2]['tied_nm'])
assert abs((tied*1e-9)**5*1.e-11*(1+(tied*1e5/299792458)**2)/(A*x)-1)<1e-12
present(1,lower,6);present(1,b/lower,5);present(1,tied,5)
present(2,1000*b/tied,2);present(2,1050/b,1)
present(18,lower*(8/9)**.2,5)
for line in log('noise').splitlines():
 if line.startswith('LVK sensitivity'):
  a=num(line);present(19,a[-3],5);present(19,a[-2],4);present(19,a[-1],4)
  if '7.5e-10' in line:present(2,b*1000/a[-2],1);present(2,a[-2],5)
 if line.startswith('heat multiplier'):present(20,num(line)[-1],5 if num(line)[0]==1 else 2)
for t in log('noise').split('N U padded Psk 377')[1].split('ratios')[0].splitlines()[1:]:
 a=num(t);values(20,a[-4:],5)
values(21,[lower*.5**.2,lower*.1**.2],3)
assert round((b/lower)**5)==24070
a=log('arm64').split('BEGIN Release 256')[1].split('END Release 256')[0]
for line in a.splitlines():
 if line.startswith('direct '):present(26,float(line.split('torque [')[1].split()[0]),8)
 if 'grad2 ' in line and line.split()[1] in '37.06 37.07 34.89 34.9 33.39 33.4'.split():
  present(25,float(line.split('delta [')[1].split()[0]),6)
print('Benchmarks checked',checks)
