"""A posteriori certificate for the continuum prolate Dirichlet form.
Run with python-flint 0.9.0. All patches and all quadrature weights are enclosed.
No fit code, FEM data or floating-point linear algebra is needed.
"""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable Python optimization (-O, -OO or PYTHONOPTIMIZE).")

from flint import arb, acb, ctx, fmpq
import sys
from functools import lru_cache
ctx.prec=int(sys.argv[1])
ctx.threads=1
print('bits',ctx.prec,flush=True)
a=arb(1)/3; b=1-a*a; c=(1-a)**2
# constants in the far field
v0=[2*b-c,2*b-2*c]; base=[-(2+v)/6 for v in v0]
co={}
for mode in range(2):
    seen=set()
    for line in open('trial%d_5.dat'%mode):
        i,j,k,m=map(int,line.split())
        assert i>=1 and j>=0 and i+j+k<=5 and 0<=k<=3 and abs(m)<8*10**17
        assert (i,j,k) not in seen
        seen.add((i,j,k))
        co.setdefault((i,j,k),[0,0])[mode]=arb(m)/10**17
    assert len(seen)==34
assert len(co)==34
def geom(p,r,v,check=False):
    if p==0:
        w=r/2; y=v; f=1; J=arb(1)/2
        B2=(w*y-a)**2+b*(1-w*w)
    else:
        l=-a if p<=2 else 1-a
        u,z=(1,v) if p%2 else (v,1)
        y=a+l*r*z; w=1-(r*u)**2/2; f=r; J=r*u*abs(l)
        B2=(l*z-r*u*u*y/2)**2+b*u*u*(1-(r*u)**2/4)
    s=w*w; t=y*y; h=1-t
    A2=(w*y+a)**2+b*(1-s)
    if check and not (A2.real>0 and B2.real>0): return
    A=A2.sqrt(); B=B2.sqrt()
    U=(A+f*B)/2; Dp=A*B; D=f*Dp
    q=a*a*s*t/(U*U); Z=1-q; C=(1+U)**2*Z
    E=C
    if check:
        # Keep a generous uniform holomorphic bound on each complex box.
        return (w.abs_upper()<2 and y.abs_upper()<2 and A.abs_upper()<8
            and (f*B).abs_upper()<8 and Dp.abs_lower()>arb(1)/64
            and U.abs_lower()>arb(1)/16 and (1+U).abs_lower()>arb(1)/4
            and Z.abs_lower()>arb(1)/16 and E.abs_lower()>arb(1)/16
            and (C-c*s*h).abs_lower()>arb(1)/4 and C.abs_lower()>arb(1)/4
            and (p==0 or w.abs_lower()>arb(1)/64))
    return s,t,h,U,Dp,D,q,Z,C,E,J
def integrands(p,r,v):
    s,t,h,U,Dp,D,q,Z,C,E,J=geom(p,r,v)
    u2=U*U
    v1=b/((1+U)*Z)*(1+3*U+(3+U)*q)
    V=(v1-c,v1-2*c+c*c*s*h/E)  # D times 4(g-1)/(s h)
    G=((C-c*s*h)/4,(C-c*s*h)**2/(4*E))
    DU=-2*U*(s*s*(t-b)+3*s*t-q*(s+3))
    FS=2*s*(1-s)*(t-b-a*a*t/u2)
    FT=2*s*h*(1-a*a/u2)
    FU=s/2*(D*(a*a+s*(b-t))+(1-s)*(s*(t-b)**2-a*a*t)+h*(s*t-a*a))/u2
    P=[arb(0),arb(0)]
    R=[D*v0[m]-V[m]*(1+s*base[m]) for m in range(2)]
    F=[(t-b-2*a*a*t)*v0[m]+b*b*h/4-4*b*a*a*t-m*c*c*h/4-v0[m]*base[m] for m in range(2)]
    sp=[1,s,s*s,s**3,s**4,s**5]; tp=[1,t,t*t,t**3,t**4]; up=[1,U,u2,U*u2]
    for (i,j,k),cc in co.items():
        ang=2*j*(2*j-1)*tp[j-1] if j else 0
        lead=2*i*(2*i-1)-2*j*(2*j+5)-6
        if i==1:
            val=lead*tp[j]+ang
            for m in range(2): F[m]+=cc[m]*val
        term=sp[i]*up[k]
        f=term*tp[j]
        dx=D*(lead-2*i*(2*i+1)*s)
        if k: dx+=k*(DU/U+2*i*FS+2*j*FT+(k-1)*FU)
        L=f*dx+term*D*ang
        for m in range(2):
            P[m]+=cc[m]*f
            R[m]+=cc[m]*(L-s*V[m]*f)
    out=[]
    for m in range(2):
        # J is the Jacobian divided by f (r on a corner patch, 1 outside).
        integral=h*h*((1+s*(base[m]+P[m]))*R[m]/Dp/s**2-F[m]*(1+1/s)*(r if p else 1))
        err=h**3*R[m]**2/(4*Dp*G[m]*s)
        out.extend((J*integral,J*err))
    return out

# Each 1d ellipse is covered by its enclosing rectangle, the other variable real.
# In patch 0, near r=0, use maximum modulus in r on a rectangle whose
# boundary stays at distance >=1/32 from zero. The apparent poles are removable.
def coverage(p,box,depth=0):
    arg=[acb(arb(z,d),arb(t,e)) for (z,d),(t,e) in ((box[0],box[1]),(box[2],box[3]))]
    if geom(p,*arg,True): return 1
    if depth>=18: return 0
    j=max(range(4),key=lambda j:box[j][1])
    z,d=box[j]; total=0
    for sg in (-1,1):
        nb=box.copy();nb[j]=(z+sg*d/2,d/2)
        n=coverage(p,nb,depth+1)
        if not n:return 0
        total+=n
    return total
def verify_panel(p,x,dx,y,dy,rho):
    u=(rho+1/rho)/2; v=(rho-1/rho)/2
    count=0
    for idx in (0,1):
        box=[(x,dx),(0,0),(y,dy),(0,0)]
        z,d=box[2*idx]
        box[2*idx]=(z,d*u);box[2*idx+1]=(0,d*v)
        if p==0 and x==dx: # full r-boundary clear of the pole
            box[0]=(x,max(box[0][1],x+fmpq(1,32)))
            box[1]=(0,max(box[1][1],fmpq(1,32)))
        if p==0 and x!=dx: assert box[0][0]-box[0][1]>=fmpq(1,32)
        n=coverage(p,box)
        if not n:return 0
        count+=n
    return count
@lru_cache(None)
def rule(n):
    return [arb.legendre_p_root(n,j,weight=True) for j in range(n)]
def panels():
    for p in range(5):
        for i in range(2):
            for j in range(2):
                x=fmpq(2*i+1,4); y=fmpq(2*j+1,4); d=fmpq(1,4)
                for rho in [fmpq(5,2),fmpq(2),fmpq(3,2),fmpq(5,4)]:
                    k=verify_panel(p,x,d,y,d,rho)
                    if k: break
                assert k
                n=1
                while not (16*arb(2)**180*arb(rho)**(-2*n)/(1-1/arb(rho))<arb(2)**-43): n+=1
                print('patch',p,i,j,'rho',rho,'boxes',k,'order',n,flush=True)
                yield p,arb(x),arb(y),arb(d),n
if __name__=='__main__':
    data=list(panels())
    print('nodes',sum(n*n for *_,n in data),flush=True)
    if len(sys.argv)>2 and sys.argv[2]=='cover': sys.exit()
    total=[arb(0) for i in range(4)]
    for p,x,y,d,n in data:
        if len(sys.argv)>2: n=int(sys.argv[2])
        for z,g in rule(n):
            for q,l in rule(n):
                vals=integrands(p,x+d*z,y+d*q)
                weight=g*l*d*d
                for m,val in enumerate(vals): total[m]+=weight*val
        print('partial',p,*(v.str(11) for v in total),flush=True)
    assert len(sys.argv)==2, 'diagnostic order only'
    for m in range(2):
        L,W=[(v+arb(0,arb(5)*arb(2)**-43))*3/8 for v in total[2*m:2*m+2]]
        print('distinct' if m==0 else 'alternating','K >=',L.lower().str(22),'width <=',W.upper().str(14),'K <=',(L+W).upper().str(22))
        lo,hi=[(147681155,147681220),(454789899,454790060)][m]
        assert L>arb(lo)/10**11 and L+W<arb(hi)/10**11 and W>0
    print('PASS')

