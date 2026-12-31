"""Reassemble the tidal problems from uncontracted coefficient tables.
Use all ambient components and solve for the full Lie stabilizer by linear constraints.
The supplied matrix, pivot lists, fitted solution and reported responses are not inputs.
"""
from pathlib import Path
import sympy as s
import json
from flint import fmpq as Q, fmpq_mat
if not __debug__: raise SystemExit('checks required')
def table(name):return json.loads(Path('lift/data/'+name+'.json').read_text())
s2=table('systems')['2']
R=s.Rational; M=s.Matrix; E=s.eye(8); zero=s.zeros(8)
H=M(s2['H']).applyfunc(R); scales=list(map(R,s2['e'])); d=s2['d']
v=s.diag(*[s.sqrt(z) for z in scales])
w=s.diag(*[s.sqrt(z) for z in d])
O=v.inv()*H*w
eta=s.diag(-1,1,1,-1,1,1,-1,-1)
L=E[:,[3,4,5,0,1,2,7,6]]
assert O.T*eta*O==eta and O.T*L*O==L
def static_check():
    x,y=s.symbols('x y')
    a=1-6/(x+2*y+3);b=1+2/(x-2*y-1)
    z=(a+b)/2;t=(a-b)/2
    T=s.diag(-1,1,1/z,-1,1,a*b/z,-1/z,-a*b/z)
    T[5,6]=T[6,5]=T[2,7]=T[7,2]=t/z
    T=(O.T*T*O).applyfunc(s.cancel)
    u=T[6,6]
    psi=(-T[:6,6]/u).applyfunc(s.cancel)
    row=(T[0,:6]-u*psi[0]*psi.T).applyfunc(s.cancel)
    A=20*s.sqrt(39)*(x-1)*(1-y*y)/(x*x+3-4*y*y)
    for var,fac,other in [(y,1-y**2,x),(x,1-x**2,y)]:
        dz=sum(row[i]*psi[(i+3)%6].diff(var) for i in range(6))
        assert not s.cancel(u*fac*dz-A.diff(other))
    print("Time connection dA^t=d[+20 sqrt39 (x-1)(1-c^2)/(x^2+3-4c^2) dphi_code] identically")
    print("sign test at (7/3,1/5), F_xphi minus opposite sign =",s.simplify(2*A.diff(x).subs({x:R(7,3),y:R(1,5)})))
    # Extract the asymptotic charge directly, including the first nonspherical coefficient.
    m0=(eta*T).subs(y,0);d0=(eta*T.diff(y)).subs(y,0)
    def lead(t,k):return R(0) if not t else s.cancel(t*x**k).limit(x,s.oo)
    q=(m0-E).applyfunc(lambda t:lead(t,1)); dip=d0.applyfunc(lambda t:lead(t,2))
    print('static projections',project(w*q*w.inv()),project(w*dip*w.inv()))
    return w*q*w.inv(),w*dip*w.inv()
form=eta*w.inv()**2
invform=form.inv()
def even(A):return (A+invform*A.T*form)/2
def project(A):
    a=even(A)
    return M([-(a[0,0]+a[6,6])/4,-3*a[3,6]/2])
charge,moment=static_check()
assert project(charge)==M([-25,0]) and project(moment)==M([-80,-390])
electric=s.diag(-2,0,0,2,0,0,-2,2)
magnetic=s.zeros(8)
magnetic[0,7]=R(2,39);magnetic[3,6]=R(-2,3);magnetic[6,3]=R(-2,13);magnetic[7,0]=2
targets=[electric,magnetic]
def col(A):return A.reshape(64,1)
def join(cols):return M.hstack(*cols)
def stack(cols):return M.vstack(*cols)
def read(m):
    def unpack(lst):
        out=zero.copy()
        for i,j,z in lst:out[i,j]=R(z)
        return out
    for name,lst in table('coef'+str(m)).items():
        if name=='bg':
            yield name,[H.inv()*unpack(t)*H for t in lst];continue
        row=[unpack(t) for t in lst[:5]]
        rotated=[v*A*v.inv() for A in row]
        t=next(a for B in rotated[:2] for a in B if a)
        # Clear the radical by the value of a full entry, including its sign.
        J=H.inv()
        ans=[J*(A/t)*H for A in rotated]+[R(one[0][-1])/t if one else R(0) for one in lst[5:]]
        yield name,ans
def solve(A,obs,Y):
    # Solve all columns at once by row reduction on the transposed graph:
    # Im(A;R) -> Im(A) must be injective. Y projected onto the basis fixes the readout.
    big=stack([A,obs])
    def flint(A):return fmpq_mat([[Q(str(t)) for t in row] for row in A.tolist()])
    def sym(A):return M(A.nrows(),A.ncols(),lambda i,j:R(str(A[int(i),int(j)])))
    b,r=flint(big.T).rref();b=sym(b)[:r,:]
    pivots=[next(i for i,z in enumerate(row) if z) for row in b.tolist()]
    assert max(pivots)<A.rows
    image=b.T*Y[pivots,:]
    assert image[:A.rows,:]==Y
    print('constraints',A.shape,'joint rank',r,'kernel',A.cols-r,'all RHS in image')
    k=obs.rows
    unit=s.diag(*([1]+[s.sqrt(39)]*(k-1)))
    out=unit.inv()*image[A.rows:,:]*unit
    print('physical K',out,'diagonals k', [s.N(out[i,i]/(2*25**5),18) for i in [0,1]])
    return out,r
def nonaxis(m):
    constraints=[];responses=[]
    for label,row in read(m):
        constraints.append(stack([col(even(a)) for a in row[:-2]]))
        ans=project(row[-1])
        if m==1:
            # Remove the dipole through the two moment variations.
            shift=join([project(charge),project(moment)]).inv()*project(row[-2])
            ans-=3*shift[0]*project(moment)+12*shift[1]*project(charge)
        responses.append(ans)
    rhs=join(list(map(col,targets)))
    if m==1:
        rhs=rhs.col_join(s.zeros(64,2))
        for t in targets:
            constraints.append(s.zeros(64,1).col_join(col(t)));responses.append(s.zeros(2,1))
    out,r=solve(join(constraints),join(responses),rhs)
    k=R(-13488,25) if m==1 else -87616
    a=R(-76736,25) if m==1 else -16000
    assert out==M([[k,a*s.sqrt(39)],[a*s.sqrt(39),k]]) and r==(32 if m==1 else 16)
nonaxis(2);nonaxis(1)
def axis():
    # Build bases by imposing the two bilinear forms instead of taking commutators of tides.
    Z=M(8,8,s.symbols('z:64'))
    split=w.inv()*L*w.inv()*s.sqrt(13)
    def basis(sig):
        eq=stack([col(Z.T*split+split*Z),col(Z.T*form-sig*form*Z)])
        a,_=s.linear_eq_to_matrix(eq,list(Z))
        return [r.reshape(8,8) for r in a.nullspace()]
    tangent,stab=basis(1),basis(-1)
    assert (len(tangent),len(stab))==(16,12)
    print('independently generated tangent and stabilizer dimensions',len(tangent),len(stab))
    inp=dict(read(0))
    bolt,south,sb,ss,ab,ass=inp.pop('bg')
    assert south==2*charge
    z=R(16,5)
    def boundary(a=zero,b=zero,c=zero,U=zero,V=zero,p=0,q=0):
        indices=[(j,6) for j in (3,4,5,1,2)]+[(3,5),(3,4),(5,0),(4,0)]
        return stack([col(even(a)),col(even(b)),col(even(c)),M([V[i] for i in indices]+[U[i] for i in indices[:5]]+[p,q])])
    def variation(q=zero,dip=zero,da=0):
        # Differentiate translated raw moments directly.
        t=s.Symbol('t')
        m,N=project(charge+t*q); dip1,J=project(moment+t*dip)
        alpha=2+t*da
        center=dip1/m
        # Spin translation at fixed reference frame and perturbation of center.
        out=M([(alpha**2-center**2)*m,(alpha**2+center**2)*N-2*center*J,J-z*N])
        return out.diff(t).subs(t,0)
    def comm(x,y):return x*y-y*x
    constraints=[];obs=[]
    for a,b,c,u,vv,r,t in inp.values():
        shift=c-R(4,3)*a+(even(a)*charge).trace()*charge/24
        constraints.append(boundary(a,b,shift,u,vv,r,t));obs.append(s.zeros(3,1))
    for group in (tangent,stab):
        for a in group:
            constraints.append(boundary(c=2*even(a),U=comm(bolt,a),V=comm(south,a)))
            obs.append(variation(comm(charge,a),comm(moment,a)) if group is stab else s.zeros(3,1))
    constraints.extend([boundary(U=sb,V=ss,p=3),boundary(U=ab,V=ass,p=R(-3,2)),boundary(b=-electric,c=z*electric)])
    obs.extend([variation(charge,moment),variation(dip=moment/2,da=1),s.zeros(3,1)])
    rhs=join([boundary(a,-2*z*a,z**2*a) for a in targets]+[boundary(b=magnetic,c=-z*magnetic)])
    K,r=solve(join(constraints),join(obs),rhs)
    assert r==60 and K==K.T and K[0,0]==R(45457776,4075) and K[1,1]==R(-183205152,815)
    assert K[0,1]==-R(52796672,4075)*s.sqrt(39)
axis()
print('PASS')
