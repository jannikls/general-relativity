from lin import *
u,v=f1,f2
A,B,pu,eu,ev=sp.symbols('A B pu eu ev')
def bracket(x,y,vec,g,i,j):
 return com(x,y,vec,g,i,j) if (x,y) in prs else -com(y,x,vec,g,i,j)
def setop(g,*entries):
 for o,l in zip('peEP',entries):op[o][g]=l
def table(g):return {o:op[o][g] for o in 'peEP'}
df=dict(zip('peEP',(u,v,0,0)))
setop(a,A+r*a,B+t*a,u-tp*a,v-rp*a)
setop(u,pu,eu,bracket('E','p',df,0,0,0),bracket('P','p',df,0,0,0))
setop(v,eu+bracket('p','e',df,0,0,0),ev,bracket('E','e',df,0,0,0),bracket('P','e',df,0,0,0))
for d0 in 'EP':
 for x,y,g,i,j,c in ((A,'p',a,2,0,r*a),(B,'e',a,2,0,t*a),(pu,'p',u,1,1,0),(eu,'e',u,1,1,0),(ev,'e',v,1,-1,0)):
  op[d0][x]=sp.factor(D(y,op[d0][g])+bracket(d0,y,table(g),g,i,j)-D(d0,c))
  print(d0,x,op[d0][x])
L=v*A-u*B-3*X*a*a/2
F,G=D('E',L),D('P',L)
qz=[sp.factor(D('E',F)-2*tp*F),sp.factor(D('P',G)-2*rp*G),sp.factor(D('P',F)-rp*F-(tp-tb)*G)]
for q in qz:print(sp.collect(sp.expand(q),[u,v,a]))
cs=sp.linear_eq_to_matrix([sp.cancel(qz[0]/u),sp.cancel(qz[1]/v)],(u,v))[0]
print('equator determinant',sp.factor(cs.det().subs(R,1)))
d=cs.det()
p1,p2=(sp.linear_eq_to_matrix([sp.cancel(qz[0]/u),sp.cancel(qz[1]/v)],(u,v))[1])
U=sp.factor(cs[1,1]*p1-cs[0,1]*p2)
V=sp.factor(cs[0,0]*p2-cs[1,0]*p1)
J=sp.factor(qz[2].subs({u:U,v:V,a:a*d},simultaneous=True))
print('remainder',str(J)[:500])
print('R=1 coeff',sp.factor(sp.diff(J,R).subs(R,1)))
assert sp.cancel(J.subs(R,1))==0
assert sp.cancel(sp.diff(J,R).subs(R,1)+72*X**2*a**2*rp*tp*(r*rp-t*tp)*d.subs(R,1))==0
