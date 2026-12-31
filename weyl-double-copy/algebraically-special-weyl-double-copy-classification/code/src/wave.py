"""Schwarzschild: all commutators and the additional closed mean form."""
import sympy as s
import itertools as it
r,t,X,a,b,u,v,w,z=s.symbols('r t X a b u v w z')
L=u*z-v*w
h=3*X*a*b/2
f=[u,v,w,z]
U=s.symbols('U:16')
V=[r,t,X,a,b]+f
def direction(R,T,H,A,B,j):
    return [R,T,H,A,B,*U[4*j:4*j+4]]
S=-h*a/(b*L)
T=-h*b/(a*L)
d=[direction(r**2,r*t-X,3*r*X,r*a+S*w,w-r*b,0),
   direction(0,0,0,S*z,z,1),
   direction(0,0,0,u,T*u,2),
   direction(r*t-X,t**2,3*t*X,v-t*a,t*b+T*v,3)]
def D(i,g):
    return sum(s.diff(g,m)*l for m,l in zip(V,d[i]))
def curl(g,p,vec):
    for i,j in it.combinations(range(4),2):
        bracket={(0,1):r*vec[1],(0,2):r*vec[2],(0,3):-p*X*g,
                 (1,2):p*(r*t+X)*g,(1,3):-t*vec[1],(2,3):-t*vec[2]}
        yield s.cancel(D(i,vec[j])-D(j,vec[i])-bracket[i,j])
eq=list(curl(0,0,f))+list(curl(a,2,[row[3] for row in d]))+list(curl(b,-2,[row[4] for row in d]))+list(curl(0,0,[a*w,a*z,b*u,b*v]))
def solve():
    m=s.linear_eq_to_matrix(eq,U)
    A=m[0].row_join(m[1])
    # Permute rows, prefer small pivots, maintain original labels
    from sympy.polys.fields import field
    K=field(V,s.QQ)[0]
    rows={i:list(map(K.from_expr,A.row(i))) for i in range(A.rows)}
    sol=[]; det=K.one
    for j in range(len(U)):
        i=min((i for i in rows if rows[i][j]),key=lambda k:(sum(len(q.numer)+len(q.denom) for q in rows[k] if q),k))
        row=rows.pop(i)
        print('pivot',j,i,s.factor(row[j].as_expr()))
        det*=row[j]
        row=[q/row[j] for q in row]
        def clear(x):
            if not x[j]:return x
            return [y-x[j]*q for y,q in zip(x,row)]
        rows={i:clear(x) for i,x in rows.items()}
        sol=list(map(clear,sol))+[row]
    for k,row in rows.items():print('constraint',k,s.factor(row[-1].as_expr()))
    print("minor",s.factor(det.as_expr()))
    assert s.cancel(det.as_expr()+27*X**3*a**6*b**3*z**2*Q**3/(64*L**7))==0
    assert s.cancel(rows[6][-1].as_expr() - 3*X*a*a*C/(2*L*Q))==0
    return dict(zip(U,[s.factor(row[-1].as_expr()) for row in sol]))

import subprocess,glob
def gb(tag,polys,sat,variables,full=False):
    fmt=lambda g:str(s.expand(g)).replace('**','^')
    q=s.Symbol('q')
    src=('ring R=0,(' if full else 'ring R=(0,X),(')+','.join(map(str,[q]+variables+([X] if full else [])))+'),dp;\noption(redSB);\nideal I='+',\n'.join(fmt(g) for g in polys+[1-q*sat])+';\nideal G=slimgb(I);\nsize(G);G;\nquit;\n'
    p=subprocess.run([glob.glob('v/lib/python*/site-packages/sage_wheels/bin/Singular')[0],'-q'],input=src,text=True,capture_output=True,timeout=140,check=True)
    print(tag,p.stdout[:600],p.stderr[:100],flush=True)
    assert p.stdout.split()==['1','G[1]=1'] and not p.stderr
    return True
unit={r:1,t:1,a:1,b:1}
def normal(g):
    return s.cancel(g.xreplace(unit)).as_numer_denom()[0]
Q=2*(h+L)
C=Q*(r*z-t*u)+4*(2*r*t-X)*(a*w*z-b*u*v)
def exceptional(g):
    E=[*eq,g,*[D(i,g) for i in range(4)]]
    return gb(str(g),[normal(l) for l in E],normal(L),[*U,*f])

print('two exceptional loci over Q(X)')
exceptional(Q)
exceptional(z)
sol0=solve()
H=s.Symbol('H')
K=2*r*t-X
Q=1+H
C=L*Q*(r*z-t*u)+2*K*(a*w*z-b*u*v)
prime={a:b,b:a,r:t,t:r,u:z,z:u,v:w,w:v}
J=lambda g:g.xreplace(prime)
pu=2*r*u-4*H*u*w/(b*Q)
ev=-4*H*v*z/(b*Q)
eu=2*a*(r*t+X-2*H*u*z/(a*b))/Q
ez=t*v-(2*K*H*(a*z*z-b*v*v)/(3*X*a*b)+2*(z*z/b+v*v/a))/Q
pz=(t*u+r*z)/2-2*(w*z/b+u*v/a)/Q
sol=dict(zip(U,[pu,eu+r*v,J(ez)+r*w,pz,eu,ev,pz,ez,J(ez),pz,J(ev),J(eu),pz,ez+t*v,J(eu)+t*w,J(pu)]))
for j in range(4):
 d[j][3:5]=[[r*a-H*a*w/b,w-r*b],[-H*a*z/b,z],[u,-H*b*u/a],[v-t*a,t*b-H*b*v/a]][j]
def DD(j,g):
    return D(j,g).xreplace(sol)+s.diff(g,H)*H*(3-H)*[w/b,z/b,u/a,v/a][j]
def reduceC(g):
    n=s.cancel(g.subs(H,h/L)).as_numer_denom()[0]
    assert s.rem(n,s.cancel(C.subs(H,h/L)),*V)==0
for l in U:reduceC(sol[l]-sol0[l])
for i in range(4):reduceC(DD(i,L)-L*[3*r-2*w/b,-2*z/b,-2*u/a,3*t-2*v/a][i])
print('all sixteen formulas and four determinant derivatives verified modulo C')
E=[2*L*H-3*X,normal(C)]+[normal(DD(i,C)) for i in range(4)]
print(list(map(s.total_degree,E)),flush=True)
for j,g in enumerate(f[:2]):
    vec=[sol[U[4*i+j]] for i in range(4)]
    p,q=1,[1,-1][j]
    for i,(l,m) in enumerate(it.combinations(range(4),2)):
        br=[r*vec[1],r*vec[2],-(p+q)*X*g,(p-q)*(r*t+X)*g,-t*vec[1],-t*vec[2]][i]
        E.append(normal(DD(l,vec[m])-DD(m,vec[l])-br))
        E.append(J(E[-1]))
        print(i, s.total_degree(E[-1]),flush=True)
print('prolonged system over Q, X an extra variable')
gb('commutators',E,Q*H*z*X*(X-2)*(X+1),[H,*f],True)

