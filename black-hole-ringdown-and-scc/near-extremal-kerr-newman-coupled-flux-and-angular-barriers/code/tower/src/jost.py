"""Adjoint incoming map with an integrable defect at infinity (selected finite systems)."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from flint import acb, arb, acb_mat
I=acb(0,1)

def incoming(r,a,b,w,m,L,S,X1,X2):
    # Jost covector [L(z), delta(z) J(z)] on (u,v)/r^3. z=1/r.
    n1,n2=L.nrows(),L.ncols()
    n=n1+n2
    H=r.imag
    assert H>199 and n1<=10 and n2<=10 and a<arb('.61') and b<arb('.26')
    assert w>arb('.399') and w<arb('.501') and abs(m)<=2
    K0=w*a*a-a*m
    c=b+a*a
    q=2*I*K0-2
    X=I*a*X1
    Y=I*a*X2
    N=178
    c3=3*I*a
    T=L-a*w*S
    U=T.transpose()
    St=S.transpose()
    B=acb_mat(n,n1)
    Z=acb_mat(n,n2)
    A=acb_mat(n,n2)
    K=acb_mat(n,n1)
    for i in range(n2): A[i,i]=1
    for i in range(n1): K[i+n2,i]=1
    AA=ZZ=Z
    KK=BB=B
    mem={}
    def divide(key,M,op):
        out=M+mem[key]*op if key in mem else M
        mem[key]=out
        return out
    def twice(key,M,op):
        o=divide(key,M,op)
        return o,divide(key+'2',o,op)
    # transpose/right multiplication throughout
    da=cz=Z
    dk=cb=B
    bp=dhb=B
    zp=dhz=Z
    dhbp=dhb
    dhzp=dhz
    z=1/r
    power=acb(1)
    weight=arb(1)
    total=arb(0)
    for j in range(N+1):
        if j:
            A=(arb(1)/j)*(3*mem['a']*Y+B*T+da)
            K=(arb(1)/j)*(3*mem['k']*X+6*B-Z*U+dk)
            da=-c3*mem['bs']+2*mem['z2']-mem['z']
            dk=-8*b*mem['bm']+4*b*mem['bm2']+c3*mem['zs']
        bn=(1/(2*I*w))*((j+2)*dhb-2*B-q*bp+3*dhbp-A*U-cb)
        zn=(1/(2*I*w))*((j+2)*dhz-2*Z-q*zp+3*dhzp-6*A+K*T-cz)
        dhb=bn-2*B+c*bp
        dhz=zn-2*Z+c*zp
        dhbp=divide('db',dhb,X)
        dhzp=divide('dz',dhz,Y)
        bp,B,zp,Z=B,bn,Z,zn
        divide('a',A,Y)
        k,k2=twice('k',K,X)
        am,am2=twice('am',A,-Y)
        cb=-c3*divide('as',A*St,X)+4*k2-2*k
        cz=-4*b*(am+am2)+c3*divide('ks',K*S,Y)
        divide('bs',B*S,Y)
        divide('zs',Z*St,X)
        twice('bm',B,-X)
        twice('z',Z,Y)
        total+=weight*(2*n)*max(abs(v).upper() for O in (A,K,B,Z) for v in O.entries())
        AA+=power*A
        KK+=power*K
        BB+=power*B
        ZZ+=power*Z
        power*=z
        weight*=3/H
    # Uni-directional stability estimate and residual proof in the finite connection section of the paper.
    error=64*total*10**6*H/N/(arb(3)**(N+1))
    print("adjoint norm sum",total.str(9),"defect allowance",error.str(9),flush=True)
    err=acb(arb(0,error.upper()),arb(0,error.upper()))
    delta=1-2*z+c*z*z
    cols=(AA,KK,delta*BB,delta*ZZ)
    return z**3*acb_mat(n,2*n,[M[i,j]+err for i in range(n) for M in cols for j in range(M.ncols())])
