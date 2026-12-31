"""Coordinates are page points (MuPDF). Keep plot reconstruction separate from inference."""
import pymupdf as pdf, numpy as np
def paths(id,n):
 with pdf.open('papers/'+id+'.pdf') as d:return d[n-1].get_drawings()
def line(d):
 pts=d['items']
 if pts[0][0]=="c":return np.array([np.array(d["rect"]).reshape((2,2)).mean(0)])
 assert all(x[0]=='l' for x in pts)
 return np.array([pts[0][1]]+[i[-1] for i in pts])
def save(name,array,head):np.savetxt('data/'+name+'.txt',array,fmt='%.13g',header=head)
p=paths('1703.08503',4)
x0,xe=p[225]['rect'].x0,p[241]['rect'].x0
zero=p[245]['rect'].y0; dy=zero-p[249]['rect'].y0
print('Fermilab anchors',x0,xe,zero,dy)
for offset,c,tag in [(0,(0,.4,1),'real'),(p[278]['rect'].y0-zero,(1,.2,1),'imag')]:
 bars=[]
 for d in p:
  if d['color'] and np.allclose(c,d['color']) and len(d['items'])==1 and d['items'][0][0]=='l':
   x,y,X,Y=d['rect']
   if x==X and Y-y>1 and x<=xe:bars.append((8*(x-x0)/(xe-x0),(zero+offset-(y+Y)/2)/dy,(Y-y)/(2*dy)))
 a=np.array(sorted(bars));print(len(a),a[-2:]);assert len(a)==75
 save('holo_'+tag,a,'MHz cross_over_tP error_over_tP Chou Fig2')
 f,y,s=a[a[:,0]>=1].T
 print(tag,f[[0,-1]],len(f),np.average(y,weights=1/s**2),np.std(y),np.sum((y/s)**2))
# Fig6 left S5 plot. Reconstruct notches from pen lifts, not pixel gaps.
p=paths('1410.6211',16)
x0,y0,xe,ye=p[1]['rect']
def grid(d):
 x,y=line(d).T
 return (x-x0)*2160/(xe-x0),(139.063-y)*.14/(ye-y0)
s5=[]
for i in range(44):
 u,l=grid(p[166+i]);v,h=grid(p[210+i]);b,z=grid(p[122+i])
 for k in range(round(u[0]),round(u[-1])+1):
  s5.append([460+k/4,np.nan,np.interp(k,b,z),(np.interp(k,u,l)-np.interp(k,v,h))/2])
a=np.array(s5);order={x[0]:i for i,x in enumerate(a)}
hits=[]
for d in p[65:122]:
 x,y=grid(d)
 for k,z in zip(x,y):
  idx=order.get(460+round(k)/4)
  if idx is not None:
   if abs(z)>=.06995:hits.append((idx,z));continue
   a[idx,1]=z
print('S5 grid',len(a),'missing incl clipping',np.isnan(a[:,1]).sum(),'plot edge contacts',len(hits))
save('s5_figure',a,'Hz Omega3 PEM sigma Fig6 digitized, nan if not reliably resolved')
b=a[np.isfinite(a[:,1])]
save('s5_resolved',b,'Hz Omega3 PEM sigma Fig6 finite diagnostic')
for lo,hi in [(460,1001),(460,537),(537,628),(628,733),(733,856),(856,1001)]:
 f,y,r,s=b[(b[:,0]>=lo)&(b[:,0]<hi)].T
 print('readable only',lo,hi,len(f),np.round(1e4*np.array([np.average(y,weights=s**-2),np.average(r,weights=s**-2),1/np.sqrt((s**-2).sum())]),4))
p=paths('2209.07543',13)
for i,t in [(314,'LIGO'),(138,'GEO'),(68,'Holometer')]:
 for j,col in enumerate(('data','noIR','IR')):
  save('Li_'+t+'_'+col,line(p[i+j]),'x y PDF pt')
p=paths('2404.14569',4)
save('Jia',line(p[69]),'x y PDF pt')
