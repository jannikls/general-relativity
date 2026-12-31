# Independent assembly of raw inhomogeneous equations. No use of lin3 pivots.
exec(open('adapt.py').read().split('def normdiff')[0])
import rank as rk
ref=L
II=range(4)
sw=rk.sw
ff=[I,V,W,Z]
ks=vals[0],vals[3],vals[4],vals[1]
def rc(i,j,p,vec):
 y,o=order[i],order[j]
 if (y,o) not in L.prs:return -rc(j,i,p,vec)
 # L.com reads its background from module globals
 return ev(L.com(y,o,dict(zip(order,vec)),C.k(1),p,0))
qa=[M[o][6] for o in order];qb=[M[o][7] for o in order]
def raw(g):
 vec=[[u,v,w,z],[w*a,z*a,u*b,v*b],qa,qb][g]
 def dr(i,j):
  if g==0:return O
  ai,bi=M0[order[i]][6:8]
  if g==1:return (ai if j<2 else bi)*ff[sw[j]]
  ij=[0,3,4,1][j]
  v0=M0[order[i]][ij]
  dk=ks[j]
  if g==2:return v0+dk*ai-h*(ai-bi)*ff[sw[j]] if j<2 else -v0-dk*ai
  return v0+dk*bi-h*(bi-ai)*ff[sw[j]] if j>=2 else -v0-dk*bi
 dd={(i,j):dr(i,j)-dr(j,i)-rc(i,j,[0,0,2,-2][g],vec) for i,j in rk.p}
 return [sum((W1[i][u0]*W1[j][v0]-W1[i][v0]*W1[j][u0])*dd[u0,v0] for u0,v0 in rk.p) for i,j in rk.p]
W1=[[Z,-W,O,O],[-V,I,O,O],[O,O,Z,-W],[O,O,-V,I]]
b0=sum([raw(j) for j in II],[])+[-h*sum(W1[i][u0]*(3*ks[u0]+sum(M0[order[u0]][6:8])) for u0 in II) for i in II]
B0=ev(q(P)).n
def printfmt(z):return str(z.n)+' / ('+str(z.d)+')'
def testkernel(Mat,at):
 out=[]
 for rel in Mat.T.nullspace():
  coeff=[eval(str(sp.cancel(z)),{'h':h,'__builtins__':{}}) if not z.is_Rational else N.k(int(z.p),int(z.q)) for z in rel]
  r0=sum(y*z for y,z in zip(coeff,b0))
  if at:
   def atminus(poly):
    a=O
    for ix,c in poly.to_dict().items():
     li=list(ix);w0=li[4];li[4]=0
     a=a+FR(N,N.c.from_dict({tuple(li):int(c)*(-1)**int(w0)}),N.one)
    return a
   r0=atminus(r0.n)/atminus(r0.d)
  if not r0.zero():
   print('residual',printfmt(r0))
   out.append(r0)
 return out
kern=testkernel(rk.M,False)
print('target P',B0)
special=testkernel(rk.M[:,:16].subs(rk.h,-1),True)
# Check full Hessian candidate modulo the necessary obstruction
def proj(i,j):
 return sum(W1[i][u0]*W1[j][v0]*M0[order[u0]][8+v0] for u0 in II for v0 in II)
delta=[proj(i,j) for i in II for j in II]+[O,h*(3-h),h*(3-h),O]
for row,bi in zip(rk.M.tolist(),b0):
 z0=bi+sum(eval(str(z),{'h':h})*y for y,z in zip(delta,row))
 if not z0.zero():
  assert divmod(z0.n,B0)[1]==0 or divmod(24*z0.n,B0)[1]==0,printfmt(z0)
print('full residual passed')
assert len(kern)==1 and (kern[0]+h*FR(N,B0,N.one)/(6*(1+h))).zero()
assert (special[2]-special[1]-4).zero()
