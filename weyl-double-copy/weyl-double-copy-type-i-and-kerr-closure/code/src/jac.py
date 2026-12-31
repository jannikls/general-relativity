from fr import *
from itertools import combinations
import pickle
C=Ctx(('k','l','m','n','h','d','e','T'))
k,l,m,n,h,d,e,T=C.g
to=lambda nd:FR(C,*[C.c.from_dict(p) for p in nd])
table=[[to(p) for p in row] for row in pickle.load(open('tower.pkl','rb'))]
op=table[:4];br=table[5:];qs=table[4]
I=range(4); O=C.k(0)
b={(i,j):row for (i,j),row in zip(combinations(I,2),br)}
bb=lambda i,j,r:b[i,j][r] if i<j else (-b[j,i][r] if i>j else O)
jac=[]
for i,j,z in combinations(I,3):
 for r in I:
  f=sum(der(op[w],bb(y,t,r))+sum(bb(y,t,u)*bb(w,u,r) for u in I) for w,y,t in [(i,j,z),(j,z,i),(z,i,j)])
  if not f.zero():jac.append(f)
print('jac',[(len(f.n),f.n.total_degree()) for f in jac])
def dump(seq,ch,name,sat):
 ring='(%s,h)'%ch if ch in ('0','32003') else ch
 s='ring R=%s,(i,k,l,m,n,d,e,T),dp;\noption(redSB);\nideal I='%ring+',\n'.join(st(f.n) for f in seq)+',1-i*'+sat+';\nideal G=slimgb(I);size(G);dim(G);if(size(G)<8){G;}quit;'
 open(name+'.sing','w').write(s)
for f in qs+jac:
 assert all(g in [h.n,-h.n,T.n,-T.n,(1+h).n,-(1+h).n] for g,_ in facs(f.d))
dump(qs+jac,'0','variable','T')
src=open('variable.sing').read().replace('(0,h)','0').replace('option(redSB);','number h=3; option(redSB);')
open('constant.sing','w').write(src)
for fn in ['constant','variable']:
 print(fn,flush=True)
 x=subprocess.run([SING,'-q',fn+'.sing'],text=True,capture_output=True,timeout=300,check=True)
 print(x.stdout,x.stderr,flush=True)
 assert x.stdout.split()==['1','-1','G[1]=1'] and not x.stderr
