from an import *
for n in (10,20,40):
 e=10.**-n
 for m in ['rd','high','gauss','dir','cr']:
  t='%s_%g_%s'%(m,e,'-1' if m=='dir' else '1')
  a=meas(t,e,2)
  print(t, 'peaks',a[1][:2],'Rhat',wq/2*a[1][1]/a[1][0]**2)
 if n==20:
  u,P,S,r=load('rd_1e-20_1')
  v,V,W,s=load('off_1e-20_0')
  for k in (1,4):
   diff=abs(r[:len(s),k]-s[:,k]);j=np.nonzero(diff)[0]
   print('prompt',k,'exact samples',j[0] if j.size else len(u),'max difference to D-8',max(diff[v<2*xs(e)-8]))
 for t in (['rd_1e-10_1_R4'+v for v in ['i','z','m1']] if n==10 else ['mix_%g_1'%e+x for x in ('-1','[0, 1]','0')]):
  a=meas(t,e,2)
  print(t, 'Rhat',wq/2*a[1][1]/a[1][0]**2)
