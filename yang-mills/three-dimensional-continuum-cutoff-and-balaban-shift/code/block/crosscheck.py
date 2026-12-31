"""Independent finite-momentum Bloch check against the real-space calculation."""
from itertools import product
from pathlib import Path
from flint import acb, acb_mat as Mat, arb, ctx, fmpq as Q
import soft

def bloch(L, q):
    # Momenta in units pi/2. All phases in these tests are Gaussian integers.
    roots = (acb(1), acb(0,1), acb(-1), acb(0,-1))
    rows = soft.geometry()
    signs = [1,1,-1,-1]
    def phase(k,u):
        return roots[sum(x*y for x,y in zip(k,u))%4]
    def incidence(k):
        a,b = Mat(24,14),Mat(24,1)
        for p,row in enumerate(rows):
            for (i,u,w),s in zip(row,signs):
                if i>=0:a[p,i]+=s*phase(k,u)
                else:b[p,0]+=s*w*phase(k,u)
        return a,b
    def adj(m):
        return m.conjugate().transpose()
    A,b=incidence(q)
    v=(adj(A)*A).solve(-adj(A)*b)
    curls=A*v+b
    vertices=[]
    for p,row in enumerate(rows):
        f=acb(0)
        prefix=[]
        for (i,u,w),s in zip(row,signs):
            a=phase(q,u)*(v[i,0] if i>=0 else w)
            prefix.append(f if s>0 else f-a)
            f+=s*a
        assert (f-curls[p,0]).contains(0)
        vertices.append((prefix,f))
    def matrix(k):
        A,_=incidence(k)
        return (adj(A)*A).inv()
    def trace(m):
        return sum(m[i,i] for i in range(m.nrows()))
    T,Z=acb(0),acb(0)
    for k in product(*(range(0,4,4//l) for l in L)):
        kp=tuple(x+y for x,y in zip(k,q))
        P,H=matrix(k),matrix(kp)
        C,D,E=Mat(14,14),Mat(14,14),Mat(14,14)
        for row,(c,f) in zip(rows,vertices):
            for j,(i,u,_) in enumerate(row):
                for h,(l,w,_) in enumerate(row):
                    if min(i,l)<0:continue
                    a=c[j]-c[h]+(1 if j<h else -1)*f/2
                    s=signs[j]*signs[h]*phase(k,w)
                    z=s*phase(k,u).conjugate()
                    C[i,l]+=z*f*f.conjugate()
                    E[i,l]+=z*a*a.conjugate()
                    if j!=h:D[i,l]+=s*phase(kp,u).conjugate()*a
        T+=trace(P*C)
        Z-=trace(P*E)+trace(P*adj(D)*H*D)
    factor=Q(1,2) if q[0]==1 else Q(1)
    return (trace(adj(curls)*curls)*factor*L[0]*L[1]*L[2],T*factor,Z*factor)

def magnetic():
    # y=cos x, multiply polynomials including every factor of sin^2 x.
    from flint import fmpq_poly
    from math import comb
    y=fmpq_poly([0,1])
    V=8*y**3-y
    def mean(p):
        return sum(p[2*i]*Q(comb(2*i,i),4**i) for i in range(p.degree()//2+1))
    for a,b,answer in [(1,0,Q(4367,8)),(0,1,Q(17231,32)),(1,-1,Q(-341,32))]:
        W=a+b*(2*y**2-1)
        L=1-y**2
        h=L*(W**2*V.derivative()**2+4*W*W.derivative()*V*V.derivative())
        h+=(L*W.derivative().derivative()-y*W.derivative()-W*V**2)**2
        assert mean(h)==answer
        if b==-1:assert mean(L*W.derivative()**2+W**2*V**2)==Q(15,4)
    print('Magnetic moments agree exactly')

def run():
    magnetic()
    ctx.prec=256
    for line in Path('exact.txt').read_text().splitlines():
        name,t,c,z,*_=line.split()
        dims,mode=name.split('_')
        q={'flat':(0,0,0),'pi':(2,0,0),'half':(1,0,0),'diag':(2,0,2)}[mode]
        values=bloch(tuple(map(int,dims)),q)
        for ball,exact in zip(values,(t,c,z)):
            assert ball.contains(acb(Q(exact))) and ball.rad()<arb('1e-50'),(name,ball,exact)
    print('All eight finite Bloch evaluations agree with the real-space tree, C and Z')

if __name__=='__main__':run()
