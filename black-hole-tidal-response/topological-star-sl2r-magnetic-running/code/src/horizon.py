"""Determine the horizon constant over QQ(s,b) by a finite jet, without fitting."""
from flux import *
F,J,A,dbl,beta,star=pickle.load(open('static.bin','rb'))
Z=pickle.load(open('decay.bin','rb'))
x=S.Symbol('x')
sig=(s-b)/s**3
def jet(t,lo,hi):
    if t==0: return S.S.Zero
    n,d=rat(t).as_numer_denom()
    N=S.Poly(n.subs(r,s+x),x)
    B=S.Poly(d.subs(r,s+x),x)
    m=min(k for (k,) in B.monoms())
    assert min(k for (k,) in N.monoms())>=m+lo or N.is_zero
    ret={}
    for k in range(lo,hi+1):
        ret[k]=S.factor(((N.nth(k+m) if k+m>=0 else 0)-sum(ret[j]*B.nth(k+m-j) for j in ret))/B.nth(m))
    return sum(a*x**k for k,a in ret.items())
def jets(M,lo=-1,hi=2): return M.applyfunc(lambda t:jet(t,lo,hi))
def coeff(f,k):
    # Keep denominators in b,s separate from powers of x, including negative powers.
    n,d=rat(f*x**4).as_numer_denom()
    assert not d.has(x)
    return S.factor(S.Poly(n,x).nth(k+4)/d)
f=jets(F)
j=jets(J)
g=jets(Z)-f*(x/(s-b)-x**2/(2*(s-b)**2))
X=[]
u=S.zeros(6,1)
for k in range(-1,2):
    for i in I:
        if k<0 and i not in (0,2): continue
        z=S.Symbol('G%d_%d'%(i,k+1))
        X.append(z)
        u[i]+=x**k*z
Pj,Qj,Rj=map(jets,(P0,Q0,R0))
assert all(coeff(e,0)==0 for e in Pj)
def op(M,y):
    a,d,e=M
    return a*y.diff(x,2)+d*y.diff(x)+e*y
# Non-log equations for y=h/sqrt(sig), at y^2, ingoing L=log(x/(s-b)).
# L^1 cancels by the exact first-order equation and L^2 by the static one.
source=Pj*(2*g.diff(x)/x+(f-g)/x**2)+Qj*g/x
source+=sig*(op(list(map(jets,cf(1))),j)+op(list(map(jets,cf(2))),f))
eq=op((Pj,Qj,Rj),u)+source
rows=[coeff(eq[i],k) for i in I for k in (-3,-2,-1,0)]
rows=[t for t in rows if t!=0]
M0,M1=S.linear_eq_to_matrix(rows,X)
Y,piv=DomainMatrix.from_Matrix(M0.row_join(M1)).rref()
assert len(X) not in piv
sub={X[k]:S.factor(row[-1]-sum(a*z for a,z in zip(row,X) if z!=X[k])) for k,row in zip(piv,Y.to_Matrix().tolist())}
print('Frobenius rows',len(rows),'rank',len(piv),'unknowns',len(X),'solutions',sub)
assert all(rat(t.subs(sub))==0 for t in rows)
def bil(y): return dot(f,Pj*y.diff(x)+jets(D)*y)-dot(f.diff(x),Pj*y)
W2=bil(u)+dot(f,Pj*g)/x+sig*dot(f,jets(Q1)*j)
Wlog=bil(g)+dot(f,Pj*f)/x
def wc(a,k):return S.factor(coeff(a,k).subs(sub))
for k in (-2,-1,0):
    print('order',k,'W2',wc(W2,k),'log',wc(Wlog,k))
    assert rat(wc(Wlog,k)-(2*sig*beta if k==0 else 0))==0
    if k<0: assert rat(wc(W2,k)-(sig*dbl if k==-1 else 0))==0
H=S.factor(wc(W2,0)/sig)
assert H.free_symbols<={s,b}
string=S.factor((H+A.subs(r,s))/2)
print('horizon finite W/sigma',H,'string',string,'split',S.factor(star-string))
assert rat(50400*string+s**2*(105*b**5+490*b**4*s-1960*b**3*s**2-2030*b**2*s**3+2051*b*s**4+436*s**5))==0
assert rat(50400*(star-string)+(b-s)**3*(65*b**4+496*b**3*s+1384*b**2*s**2+2099*b*s**3+856*s**4))==0
with open('horizon.dat','w') as stream:
    for (v,w),n in S.Poly(H,b,s).terms(): print(v,w,n.p,n.q,file=stream)
print('symbolic ingoing finite part and split OK')

# Independent check of ingoing metric regularity. Remove exp(y log(x/(s-b))).
# v=t+r*, r*'=1/(fS sqrt(fB)). The remaining analytic phase is a unit.
# sqrt(sig*fB) to linear order in x. Restore the shift through y^2 from its constraint.
m=(s-b)/s**2+b*x/(2*s**3)
# E1 acting on F1=F log+g contains Q1 F/x from differentiating the logarithm.
q1j=jets(Q1)
# Only x^-1 and x^0 needed. Expand the reciprocal separately.
j1=-(op(list(map(jets,cf(1))),g)+q1j*f/x)[1]*jet(1/R0[1,1],0,2)
assert wc(f[0]+f[2],0)==0
for k,(t0,t2,shift) in enumerate([(g[0],g[2],j[1]),(u[0],u[2],j1)],1):
    for n in (-2,-1):
        assert wc(m*shift-t0,n)==0,(k,n,wc(m*shift-t0,n))
        assert wc(t0+t2-2*m*shift,n)==0
    assert wc(t0+t2-2*m*shift,0)==0,(k,wc(t0+t2-2*m*shift,0))
    print('ingoing EF metric regular through y^%d (vv, vr, rr)'%k)
