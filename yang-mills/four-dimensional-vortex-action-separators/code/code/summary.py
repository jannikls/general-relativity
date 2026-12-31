from math import log,exp,sqrt
import statistics as st
for path,beta,reps,B,modes in [('primary',2.4,12,32,range(3)),('control',.8,8,20,(1,2))]:
 lines=open('logs/'+path+'.txt').read().splitlines()
 assert lines[1]=='18'
 data=[list(map(float,x.split())) for x in lines[2:]]
 print('beta',beta)
 print('mode N  meanF SE   exp(-meanF)    F/N²   minF maxF  swap  pooledF')
 for mode in modes:
  for n in (2,4,6,8):
   d=sorted([x for x in data if x[:2]==[mode,n]],key=lambda x:x[2])
   assert [x[2] for x in d]==list(range(reps))
   def r(x):return sum(log(x[7+2*j]/x[6+2*j]) for j in range(B))
   for x in d:
    assert len(x)==7+3*B and abs(r(x)-x[4])<1e-8
   F=[r(x) for x in d]
   f=st.mean(F); se=st.stdev(F)/sqrt(reps)
   pooled=r([st.mean(y) for y in zip(*d)])
   print('%d %d %.6f %.6f %.6g %.6f %.6f %.6f %.4f %.6f'%(mode,n,f,se,exp(-f),f/n**2,min(F),max(F),st.mean(x[5] for x in d),pooled))
