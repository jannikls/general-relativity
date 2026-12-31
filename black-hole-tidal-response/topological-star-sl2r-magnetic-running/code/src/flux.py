"""Static sources, kinetic form, normalized decaying solution at first order."""
from reduce import *
from sympy.polys.matrices import DomainMatrix
V,E,M,coeffs=pickle.load(open('even.bin','rb'))
def cf(k): return [m.diff(h,k).subs(h,0)/S.factorial(k) for m in coeffs]
P0,Q0,R0=cf(0)
P1,Q1,R1=cf(1)
P2,Q2,R2=cf(2)
D=Q0-P0.diff(r)
I=[0,2,3,4,5]
a0=r-s
d0=r-b
def simp(m): return m.applyfunc(S.factor)
def dot(a,b): return (a.T*b)[0]
def apply(T,k=0):
    a,d,e=cf(k)
    return a*T.diff(r,2)+d*T.diff(r)+e*T
def W(f,g):
    return dot(f,P0*g.diff(r)+D*g)-dot(f.diff(r),P0*g)
def solve(rows,X):
    A,B=S.linear_eq_to_matrix(rows,X)
    print('system',A.shape,flush=True)
    U=DomainMatrix.from_Matrix(A.row_join(B))
    Y,piv=U.rref()
    assert tuple(piv)==tuple(range(len(X))),piv
    return dict(zip(X,Y.to_Matrix()[:,-1]))
def tensor(F,order=0):
    # Check unprojected field equations, including supplementary constraints
    sub={x:y for x,y in zip(V,F)}
    for t in list(E)+list(M):
        if not t: continue
        x=t.subs(sub).doit()
        assert clean(x.diff(h,order).subs(h,0))==0,S.factor(x)
def static():
    X=[]
    U=S.zeros(6,1)
    for j in I:
        for k in range(-2,3+int(j==5)):
            z=S.Symbol('a%d_%d'%(j,k+2))
            X.append(z)
            U[j]+=z*r**k
    rows=[]
    for t in list(E)+list(M):
        if t==0: continue
        x=clean(t.subs(h,0).subs(dict(zip(V,U))).doit())
        rows+=S.Poly(x.as_numer_denom()[0],r,c,p).coeffs()
    rows+= [U[0].coeff(r,2)+1,U[3].coeff(r,2),U[5].coeff(r,3)]
    F=simp(U.subs(solve(rows,X)))
    assert F[2].subs(r,b)==F[3].subs(r,b) or rat((F[2]-F[3]).subs(r,b))==0
    tensor(F)
    J=S.zeros(6,1)
    J[1]=S.factor(-apply(F,1)[1]/R0[1,1])
    tensor(F+h*J,1)
    assert rat(J[1].as_numer_denom()[1].subs(r,b))!=0
    print('static and tr, all tensor equations through h OK',list(F),list(J))
    T=S.factor(dot(F,apply(F,2))-dot(J,apply(F,1)))
    assert rat(dot(F,apply(J,1))+dot(J,apply(F,1))-dot(F,Q1*J).diff(r))==0
    assert rat(dot(F,Q1*J).subs(r,b))==0
    # Unit decaying U mode has T=H=K=-r^-3, N and Maxwell source zero
    test=S.Matrix([-1,0,-1,0,-1,0])/r**3
    assert S.limit(W(F,test),r,S.oo)==-2
    print('unit U flux normalization -2')
    poly,rest=S.div(S.cancel(T*a0**2),a0**2,r)
    A=S.integrate(poly,r)
    dbl=S.factor(rest.subs(r,s))
    beta=S.factor(-rest.diff(r)/2)
    assert rat(T-A.diff(r)+2*beta/a0-dbl/a0**2)==0
    star=S.factor((A.subs(r,b)-dbl/(b-s))/2)
    print('T',T,'primitive polynomial',A,'double',dbl,'beta',beta,'star',star,sep='\n')
    assert rat(beta-s**3*(b-s)**2*(b+4*s)*(3*b+2*s)/240)==0
    assert rat(50400*star-(-65*b**7-301*b**6*s-196*b**5*s**2+140*b**4*s**3+3745*b**3*s**4-315*b**2*s**5-2520*b*s**6+420*s**7))==0
    with open('density.dat','w') as f:
        for (u,v,w),n in S.Poly(S.cancel(T*a0**2*240),r,b,s).terms(): print(u,v,w,n,file=f)
    return F,J,A,dbl,beta,star
def decay(F,beta):
    # Exact rational completion of F log((r-s)/(r-b)) with no growing part
    den=r**2*a0*d0
    dl=1/a0-1/d0
    X=[]
    Z=S.zeros(6,1)
    for j in I:
        terms=S.Poly(rat(den*F[j]),r).terms()
        num=0
        for k in range(6+int(j==5)):
            if k<2+int(j==5):
                x=S.Symbol('u%d_%d'%(j,k))
                X.append(x)
            else:
                x=-sum(a*(b**(m-k)-s**(m-k))/(m-k) for (m,),a in terms if m>k)
            num+=x*r**k
        Z[j]=num/den
    eq=apply(Z)+P0*(2*F.diff(r)*dl+F*dl.diff(r))+Q0*F*dl
    rows=[]
    for t in eq: rows+=S.Poly(S.together(t).as_numer_denom()[0],r).coeffs()
    sub=solve(rows,X)
    Z=simp(Z.subs(sub))
    for j in I:
        # Truncate log at inverse sixth order. The omitted error times F starts
        # no earlier than r^-5 in the metric and r^-4 in the potential.
        tail=sum((b**m-s**m)/(m*r**m) for m in range(1,7))
        n,d=rat(F[j]*tail+Z[j]).as_numer_denom()
        assert S.degree(n,r)-S.degree(d,r)<=(-2 if j==5 else -3)
    sig=(s-b)/s**3
    C=S.factor(rat(W(F,Z)+dot(F,P0*F)*dl))
    print('rational completion',list(Z),'Wronskian',C)
    assert rat(C-2*sig*beta)==0
    assert all(rat(t)==0 for t in apply(Z)+P0*(2*F.diff(r)*dl+F*dl.diff(r))+Q0*F*dl)
    tensor(F*S.log(a0/d0)+Z)
    print('decaying first-order solution: full tensor residual zero, heating OK')
    return Z
if __name__=='__main__':
    data=static()
    pickle.dump(data,open('static.bin','wb'))
    Z=decay(data[0],data[4])
    pickle.dump(Z,open('decay.bin','wb'))
