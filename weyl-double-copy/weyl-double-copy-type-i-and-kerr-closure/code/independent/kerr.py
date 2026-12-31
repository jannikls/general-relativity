"""Two-sided Kerr prolongation without using the inherited Hessian.
Leave the entire SL(2) matrix (u v;w z) general. No u or x chart.
"""
from ghp import *
import sympy as sp
from pathlib import Path
from functools import reduce
from operator import add
import re, subprocess, os
syms='k l m n h T u v w z'
G=setup(syms+' '+' '.join('H%d'%i for i in range(20)))
k,l,m,n,h,T,u,v,w,z=G[:10]
O=asF(0);one=asF(1)
det=u*z-v*w
p0=4*h*T**2*(w*z-u*v)+12*(k*m-l*n)-3*(k-n)*(h+1)
def normal(f,mod=False):
 f=asF(f)
 a=f.a
 if mod:a=a%p0.a
 return F(a%(det-1).a,f.b)
def times(A,y):return [sum(a*b for a,b in zip(row,y)) for row in A]
def tr(A):return list(zip(*A))
def matrix(f):return [[f(i,j) for j in I] for i in I]
def mm(A,C):return tr([times(A,y) for y in tr(C)])
def diagblock(x,y,s,t):return [[x,y,O,O],[s,t,O,O],[O,O,x,y],[O,O,s,t]]
A=diagblock(u,w,v,z)
B=diagblock(z,-w,-v,u)
K=times(A,[k,l,m,n])
r,t,lp,np=K
data,br=geometry(*K,2*h/3,T)
df=[u,v,w,z]
mean=[w,z,u,v]
da=[r-h*w,t-h*z,u-lp,v-np]
db=[w-r,z-t,lp-h*u,np-h*v]
H=mm(mm(A,[G[10+4*i:14+4*i] for i in I]),tr(A))
dh=times(A,G[26:])
def second(i,j,a):
 # differentiate a,b before setting them to unity
 t=mean[j]
 s=H[i][j^2]
 if a==0:return H[i][j]
 if a==1:return s+t*(da[i] if j<2 else db[i])
 X,Y=(da,db) if a==2 else (db,da)
 y=data[i][j]+K[j]*X[i]
 if (a==2)==(j<2):return y-dh[i]*t-h*(s+t*(X[i]-Y[i]))
 return s-y
eq=[]
for a,(vec,p) in enumerate([(df,0),(mean,0),(da,2),(db,-2)]):
 C=matrix(lambda i,j:second(i,j,a)-second(j,i,a)-br(i,j,one,vec,p,0))
 C=mm(mm(B,C),tr(B))
 eq.extend(normal(C[i][j]) for i,j in pairs)
def ddet(row):return row[0]*z+row[3]*u-row[1]*w-row[2]*v
eq.extend(normal(v) for v in times(B,[dh[i]+h*(ddet(H[i])-3*K[i]-da[i]-db[i]) for i in I]))
def pure_h(f):
 assert not any(d for i,d in enumerate(f.a.degrees()) if i!=4) or not f
 return sp.sympify(str(f.a).replace('^','**'))/sp.sympify(str(f.b).replace('^','**'))
M=sp.Matrix([[pure_h(f.part(j)) for j in range(10,30)] for f in eq])
h0=sp.Symbol('h')
select=list(M.T.rref()[1])
M0=M[select,:]
print('20 rows',select,'det',sp.factor(M0.det(method='domain-ge')))
assert sp.factor(M0.det(method='domain-ge'))==h0**3*(1+h0)**3
for line in Path('rank.dat').read_text().splitlines():
 val,*entries=map(sp.Rational,line.split())
 assert list(M0.subs(h0,val))==entries
print('all 1200 rank entries verified')
def fromsp(c):
 def poly(p):return sum((h**d[0]*fmpq(int(z.p),int(z.q)) for d,z in sp.Poly(p,h0).terms()),O)
 return poly(sp.cancel(c).as_numer_denom()[0])/poly(sp.cancel(c).as_numer_denom()[1])
def action(M,V):return [sum(fromsp(e)*z for e,z in zip(row,V) if e) for row in M.tolist()]
rhs=[-f.sub(G[:10]+[O]*20) for f in eq]
assert all(not f+q-sum(x*f.part(i) for i,x in enumerate(G[10:],10)) for f,q in zip(eq,rhs))
sol=action(M0.inv(method='DM'),[rhs[i] for i in select])
res=[normal(x-y) for x,y in zip(action(M,sol),rhs)]
print('nonzero residual quotients',[str(v/p0) for v in res if v])
assert any(res) and all(not normal(v,True) for v in res)
assert any(v and not any((v/p0).a.degrees()[5:]) and ((v/p0).a%h.a)==0 and (v/p0).a.total_degree()==1 for v in res)
special=M.subs(h0,-1)
C=special[:,:16]
print('ranks at -1',special.rank(),C.rank())
def minus(f):return asF(f).sub(G[:4]+[-one]+G[5:])
left=[minus(action(r.T,rhs)[0]) for r in C.T.nullspace()]
assert any(not (a-b-4) for a,b in product(left,repeat=2))
print('constant -1 inconsistent residual gap 4')
sol=[normal(v,True) for v in sol]
assert not any(x-y for x,y in zip(sol[16:],[O,h*(3-h),h*(3-h),O]))
print('all 28 curls/definition rows, h derivatives verified')
H=mm(mm(A,[sol[4*i:4*i+4] for i in I]),tr(A))
# differentiate frame matrix incl. determinant and the four amplitude factors
def frameprime(i):
 U,V,W,Z=H[i]
 L=diagblock(Z,-W,-V,U)
 scale=[(da[i]+db[i])/2,db[i],da[i],(da[i]+db[i])/2]
 return matrix(lambda j,k:L[j][k]+B[j][k]*(scale[j]-ddet(H[i])))
fp=[frameprime(i) for i in I]
vals=[T**2*u*v,T**2*(u*z+v*w)/2,T**2*w*z]
def first(i):
 U,V,W,Z=H[i]
 diff=[U*v+u*V,(U*z+u*Z+V*w+v*W)/2,W*z+w*Z]
 dt=data[i][5]
 scale=(db[i]-da[i])/2
 return [sum(col) for col in zip(times(fp[i],K),times(B,data[i][:4]))]+[times(A,sol[16:])[i]]+[
    x*(2*dt/T-ddet(H[i])+b)+T**2*d for x,d,b in zip(vals,diff,[scale,O,-scale])]+[dt]
table=[list(map(lambda f:normal(f,True),row)) for row in tr(mm(B,[first(i) for i in I]))]
for i,j in pairs:
 def op(c):
    return sum(B[i][d]*fp[d][j][c]-B[j][d]*fp[d][i][c] for d in I)+sum((B[i][d]*B[j][e]-B[i][e]*B[j][d])*br(d,e,O,[int(h==c) for h in I]) for d,e in pairs)
 table.append([normal(f,True) for f in times(tr(A),[op(c) for c in I])])
print('all 60 quantities independently computed without a u chart')
# pair the opposite weights u,w with v,z. Use uv=x/T^2, wz=j/T^2, uz=y/T^2+1/2, vw=y/T^2-1/2.
new=setup('k l m n h T x y j')
k,l,m,n,h,T,x,y,j=new
O=asF(0)
def convert(p):
 out=O
 for ix,c in p.to_dict().items():
    a,b,d,e=map(int,ix[6:10])
    assert a+d==b+e and not any(ix[10:])
    val=prod([v**int(q) for v,q in zip(new[:6],ix[:6]) if q],start=asF(c))
    val*=x**min(a,b)*j**min(d,e)*(y+T**2/2)**max(a-b,0)*(y-T**2/2)**max(b-a,0)/T**(2*(a+d))
    out+=val
 # divide in a context with y leading, using y^2=x*j+T^4/4
 def red(poly):
    ans=O
    for ix,c in poly.to_dict().items():
        powers=list(ix);b,powers[7]=divmod(int(ix[7]),2)
        ans+=prod([v**int(q) for v,q in zip(new,powers) if q],start=asF(c))*(x*j+T**4/4)**b
    return ans
 return red(out.a)/red(out.b)
tab=[[convert(f.a)/convert(f.b) for f in row] for row in table]
def parse(s):
 # Parse a sealed expanded polynomial without evaluating code.
 def part(poly):
    poly=poly.replace(' ','').replace('-','+-')
    ans=O
    for term in poly.split('+'):
        if not term: continue
        val=asF(-1 if term.startswith('-') else 1)
        for word in term.lstrip('-').split('*'):
            name,_,power=word.partition('^')
            arg=asF(int(name)) if name.isdigit() else new['klmnhTxyj'.index(name)]
            val*=arg**int(power or 1)
        ans+=val
    return ans
 a,b=s.split(' / (')
 return part(a)/part(b[:-1])
s=Path('adapt.log').read_text().splitlines()[1:]
ref=[parse(t) for t in s if ' / (' in t and not t.startswith('br ')]
for t in s:
 if t.startswith('br '):ref.extend(parse(u+')') for u in t[3:].strip(')').split(') '))
assert len(ref)==60
diffs=[f-y for f,y in zip(sum(tab,[]),ref) if f-y]
print('direct comparison mismatches',len(diffs),diffs[:1])
assert not diffs
from ideal import eliminate
eliminate(new,tab)
