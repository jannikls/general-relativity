"""Noncoordinate frame, second-kind connection. No imports from the package."""
import sympy as s, itertools as it, json, math
from functools import cache
from pathlib import Path
I=s.I
r,n,m,p=s.symbols('r n m p',real=True)
R=n*n+r*r; f=-2*m*r/R; d=range(4); pairs=list(it.combinations(d,2))
g=s.diag(-f,1/f,R,R); h=g.inv()
def red(x): return s.factor(s.cancel(x))
def clean(M):return M.applyfunc(red)
def null(M): assert not any(clean(M)),M
def C(i,j,k):return 2*n*int((i,j,k)==(3,2,0))-2*n*int((i,j,k)==(2,3,0))
def kos(A,i,j,k):
    return sum(C(i,j,l)*A[l,k]-C(j,k,l)*A[l,i]+C(k,i,l)*A[l,j] for l in d)
def dr(i,w):return s.diff(w,r) if i==1 else s.S.Zero
@cache
def G(i,j,k): # nabla_i E_j contravariant k
    return red(h[k,k]*(dr(i,g[j,k])+dr(j,g[i,k])-dr(k,g[i,j])+kos(g,i,j,k))/2)
@cache
def bg(a,b,c,e):
    return red(g[a,a]*(dr(c,G(e,b,a))-dr(e,G(c,b,a))+sum(
        G(e,b,l)*G(c,l,a)-G(c,b,l)*G(e,l,a)-C(c,e,l)*G(l,b,a) for l in d)))
D=s.diag(*(h[i,i]*h[j,j] for i,j in pairs))
star=R*s.Matrix(6,6,lambda a,b:s.LeviCivita(*pairs[a],*pairs[b]))*D
W=clean(s.Matrix(6,6,lambda i,j:bg(*pairs[i],*pairs[j]))*D)
null(star**2+s.eye(6));null(star*W-W*star)
null(s.Matrix(4,4,lambda i,j:sum(h[k,k]*bg(k,i,k,j) for k in d)))
U,V,J,L=[red(z.trace()) for z in [4*W**2,4*star*W**2,W**3,star*W**3]]
assert red(U+I*V-48*m**2/(r-I*n)**6)==red(J+I*L-12*m**3/(r-I*n)**9)==0
print('Koszul curvature: Ricci=0, complex invariants, Hodge signs OK')
# Noncommuting E_i acting on the incident/test amplitudes.
# E_i E_j = sym(E_i E_j) + C_ij^k E_k/2.
def spin(sign):
    v=s.Matrix([0,0,1,I*sign]);A=v*v.T
    @cache
    def dg(i,j,k,l): # l=-1 undifferentiated
        if l<0:return red(h[k,k]*(kos(A,i,j,k)/2-sum(A[k,z]*G(i,j,z) for z in d)))
        return red(h[k,k]*(A[j,k]*int(i==l)+A[i,k]*int(j==l)-A[i,j]*int(k==l))/2)
    @cache
    def data(slot):
        def term(a,b,i,j):
            if len(slot)==2:return sum(dg(j,b,a,l) for l in d if tuple(sorted((i,l)))==slot)
            k=slot[0]
            return (int(k==i)*dg(j,b,a,-1)+dr(i,dg(j,b,a,k))+
               sum(C(i,l,k)*dg(j,b,a,l)/2+dg(j,b,l,k)*G(i,l,a)+G(j,b,l)*dg(i,l,a,k)
               -C(i,j,l)*dg(l,b,a,k)/2 for l in d))
        @cache
        def cur(a,b,i,j):return red(g[a,a]*(term(a,b,i,j)-term(a,b,j,i)))
        ric=s.Matrix(4,4,lambda a,b:sum(h[k,k]*cur(k,a,k,b) for k in d))
        tr=red((ric*h).trace()); S=clean(ric-tr*g/4)
        P=ric/2-tr*g/12
        def weyl(a,b,i,j):
            return cur(a,b,i,j)-g[a,i]*P[b,j]+g[b,i]*P[a,j]+g[a,j]*P[b,i]-g[b,j]*P[a,i]
        Z=clean(s.Matrix(6,6,lambda i,j:weyl(*pairs[i],*pairs[j]))*D)
        null(Z*star-star*Z)
        return Z,clean(h*S*h)
    return data
left,right=spin(-1),spin(1)
def con(Z,A,B):
    # ordered antisymmetric pairs restored explicitly
    return sum(Z[i,j]*g[c,c]*g[e,e]*(A[a,c]*B[b,e]+A[b,e]*B[a,c]-A[b,c]*B[a,e]-A[a,e]*B[b,c])
       for i,(a,b) in enumerate(pairs) for j,(c,e) in enumerate(pairs) if Z[i,j]!=0)
@cache
def pair(i,j):
    X,A=left(i);Y,B=right(j)
    M=X*Y+Y*X
    v=[(K*M).trace() for K in (4*s.eye(6),4*star,3*W,3*star*W)]
    v.extend([2*(g*A*g*B).trace(),2*con(W,A,B),2*con(star*W,A,B)])
    for H in (s.eye(6),star):
        for u in range(3):
            T=s.diag(*[int(min(k,2)==u) for k in d])
            v.append(con(H*X,B,T)+con(H*Y,A,T))
    return clean(s.Matrix(v))
# Adjoint each derivative word, retain frequency powers 4 and 3.
# At most two horizontal slots contribute. The ordered second moment
# at the axis is n*omega [[1,i],[-i,1]].
slots=[(0,),(1,)]+list(it.combinations_with_replacement(d,2))
Q=s.zeros(13,1);K=Q.copy();N=Q.copy()
for i,j in it.product(slots,repeat=2):
    word=i[::-1]+j
    hor=[l for l in word if l>=2]
    k=len(word)
    if k-len(hor)//2<3 or len(hor) not in (0,2):continue
    M=(-1)**len(i)*pair(i,j)
    l=word.count(1)
    if hor:
        t=1 if hor[0]==hor[1] else I*(hor[1]-hor[0])
        if i[0]>=2 or j[0]>=2:t=int(hor[0]==hor[1])
        K-=n*t*p**l*M
    elif k==4:
        Q+=p**l*M
        if i.count(1): N+=I*i.count(1)*p**(l-1)*M
    else:K+=I*p**l*M
K+= (N*R).diff(r)/R
Q,K,N=[clean(-R**2*x/4) for x in (Q,K,N)]
print('p=0 fourth, third, multiplier-prime')
for i in range(7):print(i,*[z[i].subs(p,0) for z in (Q,K,N)])
q,k=[z.subs(p,0) for z in (Q,K)]
c1=(r*r-3*n*n)/(16*m*r*R);c2=n*(3*r*r-n*n)/(16*m*r*r*R)
null(s.Matrix(q[2:4]+q[5:7])-s.Matrix([3*c1,3*c2,4*c1,4*c2]))
E,O=[red(k[a]-3*k[a+3]/4) for a in (2,3)]
assert red(E-9*n*(r*r-n*n)/R**3)==red(O+9*(r**4-6*r*r*n*n+n**4)/(4*r*R**3))==0
for t,b in [(1,0),(2,0),(1,s.S.Half),(1,s.Rational(1,3))]:
    print('cubic r,n',t,b,E.subs({r:t,n:b}),O.subs({r:t,n:b}))
print('tuned',E,O)
def box(z):return red((R*f*z.diff(r)).diff(r)/R)
F,H=box(U),box(V)
e=s.eye(13)
u,v,j,l,ss,b,db=[e[:,i] for i in range(7)]
eight=[2*U*u,V*u+U*v,2*V*v,U*ss,V*ss]
cols=[U*j+J*u,U*l+L*u,V*j+J*v,V*l+L*v,-2*F*u,-H*u-F*v,-2*H*v,
      J*ss,L*ss,U*b,U*db,V*b,V*db,-F*ss,-H*ss]
for offset in (7,10):
    for z in (U,V):
        cols.append(sum((e[:,offset+a]*h[a,a]**2*(int(a==1)*z.diff(r,2)-G(a,a,1)*z.diff(r)) for a in range(3)),s.zeros(13,1)))
def eqs(cols,q,k,dq):
    Wt=s.Matrix.hstack(*cols)
    return (q.T*Wt).col_join(k.T*Wt+dq.T*Wt.diff(r))
A=clean(eqs(cols,q,k,N.subs(p,0)));B=clean(eqs(eight,q,k,N.subs(p,0)))
null(B[:,0]-4*B[:,3]);null(A[:,4]-4*A[:,13])
for vals in [(-s.S.Half,0,1),(-1,0,2),(-s.S.Half,1,1)]:
    print('octic samples',vals,B[:,:3].subs(dict(zip([m,n,r],vals))))
def coeffs(A):
    rows=[]
    for i in range(A.rows):
        den=s.lcm([s.denom(s.cancel(x)) for x in A[i,:]])
        cc=[s.Poly(red(x*den),r,n,m).as_dict() for x in A[i,:]]
        rows.extend([[c.get(k,0) for c in cc] for k in set().union(*cc)])
    return s.Matrix(rows)
def rot(w):return s.Matrix([[int(i in (4,6)) for i in range(w)]])
def info(M,size=7):
    Z=M.nullspace()
    V=s.Matrix([list(v[:size]) for v in Z]) if Z else s.zeros(0,size)
    print(M.shape,'rank',M.cols-len(Z),'projection',V.rank(),V.rref()[0][:V.rank(),:].tolist())
    return V.rank()
rec=json.load(open('logs/matrices.json'))
for name,test in [('octic',B),('Taub',A[:,:7].subs(n,0)),('bare',A[:,:7]),('eight',A[:,:15]),('twelve',A),('allSS',(A[1,:]-A[0,:]*k[4]/q[4])[:,list(range(7))+list(range(15,19))].applyfunc(red))]:
    print(name)
    M=coeffs(test);info(M,3 if name=='octic' else 7)
    if name!='Taub':
        S=s.Matrix(rec[name]).applyfunc(s.sympify)
        assert M.rank()==S.rank()==M.col_join(S).rank()
        if name!='octic':info(M.col_join(rot(M.cols)))
def tilt(t,b):
    sub={r:1,n:b,m:-s.S.Half,p:t}
    a,c,dq=[z.subs(sub) for z in (Q,K,N)]
    wt=s.Matrix.hstack(*cols)
    w=wt.subs(sub)
    return clean((a.T*w).col_join(c.T*w+dq.T*wt.diff(r).subs(sub))),s.Matrix([[a[4],0],[c[4],dq[4]]])
rows=[]
for t in (1,-1,2,-2):
    for b0 in (s.S.Half,s.Rational(1,3),0):rows.extend(tilt(t,b0)[0].tolist())
null(s.Matrix(rows)-s.Matrix(rec['tilt']).applyfunc(s.sympify))
info(coeffs(A).col_join(rot(19)).col_join(s.Matrix(rows)))
Y=[];raw=[]
for idx in range(-4,5):
    block=[]
    for z in (0,1,-1,2,-2):
        t=s.Rational(z,3); b0=s.Rational(idx,5)
        assert abs(t)<1+b0**2
        a,ss2=tilt(t,b0)
        block.extend(a[:,list(range(7))+list(range(15,19))].row_join(ss2).tolist())
        raw.extend(a.tolist())
    # Eliminate by the first pair of independent equations
    M=s.Matrix(block);idxs=M[:,11:].T.rref()[1];assert len(idxs)==2
    P=M[list(idxs),:];X=M[:,:11]-M[:,11:]*P[:,11:].inv()*P[:,:11]
    Y.extend([list(X[i,:]) for i in range(10) if i not in idxs])
Y=s.Matrix(Y); null(Y-s.Matrix(rec['quotient']).applyfunc(s.sympify))
print('tilted real parameters only, twelve completions');info(s.Matrix(raw).col_join(rot(19)))
print('quotient, all rows matched');info(Y);info(Y.col_join(rot(11)))
def norm(row):
    d=math.lcm(*(int(s.denom(x)) for x in row)); nums=[int(x*d) for x in row]; c=math.gcd(*nums) or 1
    return [v//c for v in nums]
real=s.Matrix([norm(list(s.re(Y[k,:]))) for k in range(Y.rows)])
inds=real.T.rref()[1]
Z=real[list(inds),:].col_join(rot(11))
assert Z.tolist()==json.load(open('logs/selected.json'))
D=Z.det(method='berkowitz')
assert D==int(Path('logs/minor.txt').read_text().split()[0])!=0
print('indices',inds,'Berkowitz determinant',D)
print('PASS')
