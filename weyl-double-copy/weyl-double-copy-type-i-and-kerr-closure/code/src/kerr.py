import pickle,sys
import lin as L, sympy as sp
from fr import *
nm=('r','rp','X','t','tp','R','a','b','f1','f2','f3','f4')
C=Ctx(nm); r,rp,X,t,tp,R,a,b,u,v,w,z=C.g; G=dict(zip(nm,C.g))
sol,con=pickle.load(open('sol_kerr.pkl','rb'))
def cv(e):
 n,d=sp.fraction(sp.together(e)); ev=lambda x:FR(C,C.c.from_dict({tuple(m):int(k) for m,k in sp.Poly(x,*sp.symbols(nm)).terms()}),C.one)
 return ev(n)/ev(d)
order='peEP'
M={o:[cv(sol[o+n] if i>=8 else L.op[o][sp.Symbol(n)]) for i,n in enumerate(nm)] for o in order}
swap=[1,0,2,4,3,5,7,6,11,10,9,8]
prime=lambda m:C.c.from_dict({tuple(k[i] for i in swap):v for k,v in m.to_dict().items()})
def pr(f):return FR(C,prime(f.n),prime(f.d))
for o in 'pE':
 for j in [8,10]:
  M[o][j]=pr(M[order[3-order.index(o)]][swap[j]])
D=u*z-v*w; B=3*X*a*b+2*D; A=3*X*a*b-2*D
bad=[R,a,b,X,D,B,A]
P=max(facs(cv(con[0]).n),key=lambda e:len(e[0]))[0]
q=lambda e:FR(C,e,C.one)
L.rb,L.rpb,L.tpb,L.tb,L.r,L.rp,L.t,L.tp,L.X,L.Xb=r/R,rp/R,-t/R,-tp/R,r,rp,t,tp,X,X/R**3
def cm(i,p,j):
 d={o:M[o][i] for o in order}
 return [der(M[o],d[y])-der(M[y],d[o])-L.com(o,y,d,C.g[i],p,j) for o,y in L.prs]
def factor(f):return [(len(g),i,str(g)[:65]) for g,i in facs(f)]
for row in M.values():
 for f in row:
  for div,pow0 in facs(f.d):
   assert any(div in (x.n,-x.n) for x in [a,b,D,B,R])
for i0,(u0,v0) in enumerate([(1,1),(-1,-1),(0,0),(1,-1),(-1,1),(0,0)]):
 assert all(y0.zero() for y0 in cm(i0,u0,v0))
print('36 background commutators and candidate denominators passed')
