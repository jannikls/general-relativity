from assemble import read,values,Q,c,say
def credits(p):
 costs=[[Q(0)]*192 for _ in range(8)]
 jobs=c.defaultdict(list)
 for row,(v,) in read('credit',p):
  m,l,lo,hi,*_,a,b,h=row
  assert 2<=m<=120 and l==m and a==4000000 and b==4280000
  jobs[m].append((lo,hi))
  y=values(v,-1)[5:];assert len(y)==8*193
  for j in range(8):
   for i in range(192):costs[j][i]+=y[j*193+i+1]
 assert set(jobs)==set(range(2,121))
 for m in jobs:
  end=-10000
  for a,b in sorted(jobs[m]):assert end<=a<b;end=b
 floors=[min(row)*10**6//1 for row in costs]
 print('credit',p,len(jobs),floors,flush=True)
 return floors
if __name__=='__main__':credits(256)
