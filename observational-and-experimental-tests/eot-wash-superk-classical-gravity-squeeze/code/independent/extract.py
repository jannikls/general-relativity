from pathlib import Path
import numpy as np,re,tarfile,csv,hashlib,subprocess,collections,json
t=Path('.')
data=t/'data'
def table(file):return list(csv.reader(open(data/(file+'.csv'))))[1:]
kit=Path('.work/kit.txt').read_text().splitlines()
rows=[]
for pg in range(158,163):
 s=' '.join(x.split()[3] for x in kit if x.startswith(str(pg)+' ')).split('N54 [fNm]')[1].split('A.2')[0]
 ids=re.findall('[kr]un[0-9]{4}[ad]?',s)
 pairs=re.findall(r'(-?[\d.]+) ± ([\d.]+)',s)
 assert len(pairs)==4*len(ids)
 m=len(ids)-1
 # PDFKit streams most of the page in columns and then the last row.
 # The first two s and 120 pairs on PDF page 160 appear row-major.
 if pg==160:pairs=pairs[:1]+pairs[2:3]+pairs[4:m+2]+pairs[1:2]+pairs[3:4]+pairs[m+2:]
 for k,x in enumerate(ids):
  r=[x]+sum([list(pairs[j*m+k] if k<m else pairs[-4+j]) for j in range(4)],[])
  rows.append(r)
print('Rows compared by PDFKit:',len(rows))
for a,b in zip(rows,table('torque'),strict=True):
 if a!=b:print('DISAGREE',a,b)
assert len(rows)==len(set(r[0] for r in rows))==95 and rows==table('torque')
with open('.work/torques','w') as f:
 for r in rows:print(r[0][3:7],*r[1:],file=f)
print('IDs and all 760 numeric tokens identical. kun=',sum(r[0][0]=='k' for r in rows))
# Compare the 66 validation rows in raw content order, normalizing PDF superscripts.
txt=subprocess.check_output(['pdftotext','-raw',data/'raw/lee.pdf','-']).decode()
a=' '.join(txt.replace('×10','e').split()).replace('e ','e')
for r in table('yukawa'):
 line=' '.join(r[:2]+['±']+r[2:])
 assert line in a,line
print('Lee Table 11.4 all',len(table('yukawa')),'rows present')
v=np.array([float(i[-1]) for i in table('fig5a')])
print('EW Fig 5a unique,median,MAD,below4',len(v),np.median(v),np.median(abs(v-np.median(v))),sum(v<4))
# Extract plot data from whiskers (instead of m20 marker tokens).
with tarfile.open(data/'raw/sk.tar') as arc:
 def ps(n):return ' '.join(arc.extractfile('figures/%s.ps'%n).read().decode('latin1').split())
 for n,l,count in [(12,'angles',18),(10,'efficiency',11)]:
  st=ps(n)
  vv=re.findall(r'(\d+) (\d+) m (\d+) Y s \1 (\d+) m (\d+) Y s \d+ (\d+) m (\d+) X s',st)
  found=[]
  for vals in vv:
   x,base,dy,top,h,y,w=map(int,vals)
   if n==12 and not (333<=x<=2001 and 683<=y<=2393):continue
   if n==10 and len(found)>=11:break
   if n==12 and w not in [47,48]:continue
   assert abs(base+dy-y)<=1 and abs(top-y)<=1
   if n==12:
    k=round((y-683)/6.84)
    assert abs((y-683)/6.84-k)<.15 and abs((top+h-base)/13.68-k**.5)<.2
    found.append([x,y,round((x-333)*70/1668)+20,k,int(x!=333)])
   else:
    mid=16+74*(x-227)/1814
    found.append([round(mid-74*w/1814),round(mid+74*w/1814),x,y,(y-227)/1814])
  print('SK Fig',n,'whiskers',found)
  assert len(found)==count and np.allclose(found,np.array(table(l),float),rtol=0,atol=1e-14)
  np.savetxt('.work/'+l,found)
