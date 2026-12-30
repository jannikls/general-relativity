"""Independent interval intersections and falsification tests for the two added grids."""
from verify import Ball,balls,rows,one,table,records,require,D,compare,common
from decimal import getcontext
getcontext().prec=200
pi=D('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038')
lookup={r[0]:r[1:] for r in table('phases')}
base={(m,int(n)):(Ball(e),Ball(d)) for m,n,e,t,l,r,d in table('roots')}
def phases(ls):
 data={}
 for m,*r in rows(ls,'PH'):
  a=balls(r)
  require(m not in data and len(a)==4 and all(b.hits(Ball(ref)) for b,ref in zip(a,lookup[m])),'phase identity')
  data[m]=a
 return data
def prediction(p,n):
 s,d,t,k=p
 return ((-D(n)*pi-d.m-t.m)/s.m).exp()/2
def warm(ls):
 p=phases(ls)['2.3']
 ratio=(pi/p[0].m).exp()
 prev=None
 warm=rows(ls,'WARM')
 require([i[0] for i in warm]==list('012345') and len(rows(ls,'RATIO'))==5,'warm coverage')
 for n,(_,e,t,z,l,r) in enumerate(warm):
  e,t,z,l,r=balls([e,t,z,l,r])
  require(l.sign*r.sign==-1 and e.l>0 and t.l>0 and e.r<e.l*D('2e-32') and t.r<t.l*D('3e-32'),'warm signs or radii')
  require(abs(t.m-e.m/(4*pi*(1+e.m)))<=t.r+e.r and abs(e.m/prediction(p,n)-1-z.m)<=z.r+2*e.r/e.l,'temperature and offset')
  for j,v in enumerate((e,t,z,l,r)):compare(('warm',n,j),v)
  if prev:
   i,x=rows(ls,'RATIO')[n-1];x=Ball(x)
   require(int(i)==n-1 and x.u<0 and x.r<D('1e-25') and prev.l/t.u/ratio-1<=x.u and prev.u/t.l/ratio-1>=x.l,'warm ratio')
   compare(('warm ratio',n),x)
  prev=t
def grid(ls,masses):
 p=phases(ls)
 require(set(p)==masses and ls[-2:]==['DONE','CLEAN'] and ls[0].endswith('BITS 1152'),'fine inputs')
 out={}
 for m,n,e,z,h,l,r in rows(ls,'DIRECT'):
  k=m,int(n)
  e,z,h,l,r=balls([e,z,h,l,r])
  require(k not in out and l.sign*r.sign==-1 and h.l>0 and z.u+h.u<0,'fine signs')
  require(h.u+z.r<abs(z.m)*D('1.001e-7') and e.r/e.l<D('1e-135'),'fine width')
  require(max(v.r for v in p[m][:3])<D('1e-136') and abs(prediction(p[m],k[1])/e.m-1)<D('1e-134'),'absolute phase')
  a,b=base[k]
  require(e.hits(a) and z.l-h.u<=b.u and b.l<=z.u+h.u,'primary intersection')
  require((z.norm+h.u<D('1e-30'))==(k not in [('1.4',10),('1.4366',10)]),'exceptions')
  require(k[1]!=20 or z.norm+h.u<D('3.043e-58'),'refined upper bound')
  out[k]=((z.l-h.u)/e.l**2,(z.u+h.u)/e.u**2)
  for j,v in enumerate((e,z,h,l,r)):compare(('fine',k,j),v)
 require(set(out)=={(m,n) for m in masses for n in range(10,21)},'fine grid')
 for m in masses:
  for n in range(10,20):
   a,b=out[m,n];x,y=out[m,n+1];v=p[m][3]
   require(v.u<0 and max(abs((x-b)/v.u-1),abs((y-a)/v.l-1))<D('5e-6'),'drift differences')
def main():
 for host in ['studio','hetzner3']:
  log=records('warm-'+host+'.log')
  require(log.count('DONE')==2,'warm runs')
  for bits in ['256','512']:warm(log.split('RUN '+bits+'\n')[1].split('DONE')[0].splitlines())
 a={'2.3','1.4','1.0'};b={'0.5','2.0','1.4366'}
 for tag,ms in [('a',a),('b',b),('c',a|b)]:
  log=records('resolved-'+tag+'.log').splitlines()
  grid(log,ms)
 require(len(common)==365,'joint intersection count')
 print('Six warm brackets, five ratios, 66 resolved offsets, 60 differences and 365 joint intersections passed')
 for j,value in [(2,'1'),(3,'0'),(4,'-1'),(5,'0'),(6,'0')]:
  case=log[:];idx=next(i for i,row in enumerate(case) if row.startswith('DIRECT '))
  row=rows(case,'DIRECT')[0]
  row[j]=value;case[idx]='DIRECT '+' '.join(row)
  common.clear()
  try:grid(case,a|b)
  except ValueError:continue
  raise ValueError('surviving direct corruption')
 print('Five independent corruptions rejected')
if __name__=='__main__':main()
