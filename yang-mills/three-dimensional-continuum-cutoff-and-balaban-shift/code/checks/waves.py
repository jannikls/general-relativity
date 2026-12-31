"""Independent transverse projection. Expand in REAL q and complete the square
in the second-order term of D* K(k+q)^(-1) D. No manuscript code or
coefficients as computational inputs. Compare Taylor records only as a check."""
from check import M,Q,Polynomial as Poly, Path, rows, arc, diff, dot, product, agree, ctx, arb
from flint import acb, acb_mat as Mat
import sys,time
def phase(x):return Poly([1,x,Q(x*x,2)])
def generate():
    # Normal equations via rectangular incidence times unknowns. Polynomial t=iq
    # is used only for the exact external solution and vertices.
    Ap=[M(24,14) for j in range(3)]
    b=[M(24,1) for j in range(3)]
    for p,row in enumerate(rows):
        for a,u,w,s in row:
            for j,h in enumerate(phase(u[0]).coeffs()):
                if a<0: b[j][p,0]+=w*s*h
                else: Ap[j][p,a]+=s*h
    A=Ap[0]; L=(A.transpose()*A).inv()
    y=[]; curls=[]
    for j in range(3):
        part=b[j]+sum((Ap[j-i]*v for i,v in enumerate(y)),M(24,1))
        grad=A.transpose()*part
        for i,v in enumerate(curls): grad+=(-1)**(j-i)*Ap[j-i].transpose()*v
        y.append(-L*grad)
        curls.append(part+A*y[-1])
    assert not curls[0] and (curls[1].transpose()*curls[1])[0,0]==Q(1,2)
    result=[]
    for p,row in enumerate(rows):
        v=[s*phase(u[0])*(Poly([h[a,0] for h in y]) if a>=0 else w) for a,u,w,s in row]
        f=sum(v)
        assert all(f[i]==curls[i][p,0] for i in range(3))
        for j,(a,u,_,s) in enumerate(row):
            if a<0:continue
            for l,(b,o,_,h) in enumerate(row):
                if b<0:continue
                g=s*h
                distance=f/2 if j==l else f/2-arc(v,j,l)
                D=phase(-u[0])*distance*(0 if j==l else g)
                def square2(p):return g*(2*p[0]*p[2]-p[1]**2)
                result.append((a,b,*diff(o,u),g,D[0],D[1],D[2],square2(distance),square2(f)))
    assert len(result)==164
    assert Path('soft.dat').read_text()==''.join(' '.join(map(str,row))+'\n' for row in result)
    print('Rectangular least squares: flat at zero, tree 1/2, 164 cyclic-arc records exact')
    return result
def modes(records):
    # Sparse list by harmonic; form q^2 coefficients of K,E,C directly.
    maps=[{} for _ in range(8)]
    for a,b,i,j,k,g,d0,d1,d2,e,c in records:
        for index,h in enumerate((g,i*g,-Q(i*i*g,2),d0,d1,-d2,-e,-c)):
            if not h:continue
            dic=maps[index]
            key=(a,b,(i,j,k))
            dic[key]=dic.get(key,Q(0))+h
    return [[(a,b,u,h) for (a,b,u),h in dic.items() if h] for dic in maps]
def adj(A):return A.conjugate().transpose()
def pair(A,B):return (A*B).trace().real
def integrate(n):
    blocks=modes(generate())
    roots=[acb(Q(2*i,n)).exp_pi_i() for i in range(n)]
    orders={u for m in blocks for _,_,u,_ in m}
    weights={h:[r*h for r in roots] for h in {v for m in blocks for *_,v in m}}
    def calc(m):
        A=Mat(14,14)
        for a,b,u,h in m:A[a,b]+=weights[h][indices[u]]
        return A
    T=arb(0);Z=arb(0);S=[arb(0),arb(0)]; count=0
    for xyz in product(range(n),repeat=3):
        neg=tuple((-k)%n for k in xyz)
        if neg<xyz: continue
        mult=1 if xyz==neg else 2
        indices={u:dot(xyz,u)%n for u in orders}
        K,K1,K2,D,D1,D2,E,C=map(calc,blocks)
        P=K.inv()
        det=K.det()
        assert det.imag.contains(0) and det.real>393215
        X=P*D
        residual=D1-K1*X
        # Coefficient in real q, using i*(D1-K1*X) for the residual.
        norm2=pair(P,adj(residual)*(P*residual)+adj(X)*(2*D2-K2*X))
        z=-pair(P,E)-norm2
        t=pair(P,C)
        weight=(det.real/1048576)**8
        T+=t*mult; Z+=z*mult; count+=mult
        for u,N in enumerate([2,3]):
            val=N*N*z-(N*N-2)*t/4
            S[u]+=weight*val*val*mult
    assert count==n**3
    T/=count; Z/=count
    print('n',n,'points',count,'T(q^2)',T.str(32),'Z(q^2)',Z.str(32))
    for j,N in enumerate((2,3)):
        avg=N*N*Z-(N*N-2)*T/4
        rms=(S[j]/count).sqrt()
        low,high=avg-rms/4000,avg+rms/4000
        for tag,val in zip(('mean','rms','lower','upper'),(avg,rms,low,high)):
            label=f'soft.SU{N}.'+tag
            print(label,val.str(53 if ctx.prec==256 else 115))
            if n==32:agree(label,val)
        if n==32:
            left,right=[(-77504,-77353),(-192633,-192255)][j]
            assert left<100000*low<100000*high<right
if __name__=='__main__':
    ctx.prec=int(sys.argv[1])
    t=time.monotonic()
    print('START independent real-q',ctx.prec)
    integrate(int(sys.argv[2]) if len(sys.argv)>2 else 32)
    print('PASS independent real-q',ctx.prec,'seconds',round(time.monotonic()-t,3))
