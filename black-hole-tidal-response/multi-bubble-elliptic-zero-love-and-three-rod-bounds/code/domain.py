"""Independent check for the original 20 panels. Explicit dyadic rectangle widths rounded up.
The difference of the distances bounds q. This avoids interval division by U in q."""
import sys,itertools
from fractions import Fraction as Q
import flint
from flint import arb as B,acb as C,ctx
ctx.prec=int(sys.argv[1])
ctx.threads=1
print(flint.__version__,"bits",ctx.prec,"threads",ctx.threads)
def need(p):
    if not p: raise ValueError("unverified")
def quadrature(n,rho):
    def error(n): return 2**184*rho**(-2*n)/(1-1/rho)
    need(error(n)<Q(1,2**43)<=error(n-1))
    pairs=[B.legendre_p_root(n,j,weight=True) for j in range(n)]
    need(all(w>0 and abs(x)<1 for x,w in pairs))
    need(all(pairs[j][0]>pairs[j+1][0] for j in range(n-1)))
    terms=[g for _,g in pairs]
    for k in range(2*n):
        discrepancy=sum(terms)-B(1+(-1)**k)/(k+1)
        need(discrepancy.contains(0) and abs(discrepancy)<B(2)**(35-ctx.prec))
        terms=[t*x for t,(x,_) in zip(terms,pairs)]
    print("order",n,"rho",rho,"error in units 2^-43",float(error(n)*2**43),"moments checked",2*n)
quadrature(87,Q(5,2))
quadrature(115,Q(2))
def test(p,r,v):
    if not (abs(r)<2 and abs(v)<2): return False
    if p:
        k=(B(-1) if p<3 else B(2))/3
        u,z=(C(1),v) if p in (1,3) else (v,C(1))
        w=1-r*r*u*u/2
        y=B(1)/3+k*r*z
        short2=(k*z*w-r*u*u/6)**2+8*u*u/9*(1-r*r*u*u/4)
        scale=r
        if not (abs(w)>B(1)/64): return False
    else:
        w=r/2
        y=v
        short2=1-2*w*y/3+(y*y-B(8)/9)*w*w
        scale=1
    long2=(w*y+B(1)/3)**2+8*(1-w*w)/9
    if not (long2.real>0 and short2.real>0 and abs(w)<2 and abs(y)<2): return False
    left=long2.sqrt()
    small=short2.sqrt()
    right=scale*small
    U=(left+right)/2
    Z=1-(left-right)**2/4
    product=(1+U)**2*Z
    return (abs(left)<8 and abs(right)<8 and abs(left*small)>B(1)/64 and
        abs(U)>B(1)/16 and abs(1+U)>B(1)/4 and abs(Z)>B(1)/16 and
        abs(product)>B(1)/4 and abs(product-4*w*w*(1-y*y)/9)>B(1)/4)
def certify(p,i,j,direction):
    # All data dyadic in double, with no rounding at any of the prescribed depths.
    # rho=2.5 gives (0.3625,0.2625), rho=2 gives (0.3125,0.1875).
    shape=(0.3125,0.1875) if p in (3,4) and i==0 and j==1 else (93/256,68/256)
    centre=(0.25+i/2,0,0.25+j/2,0)
    widths=list((0.25,0)*2)
    widths[2*direction:2*direction+2]=shape
    if not p:
        if i==0:
            widths[0]=max(widths[0],9/32)
            widths[1]=max(widths[1],1/32)
        else: need(centre[0]-widths[0]>=1/32)
    count=0
    queue=[(list(centre),widths,0)]
    while queue:
        midpoint,size,depth=queue.pop()
        coords=[B(m,d) for m,d in zip(midpoint,size)]
        if test(p,C(*coords[:2]),C(*coords[2:])):
            count+=1
            continue
        need(depth<32)
        # Cycle among the available real dimensions.
        active=[k for k,d in enumerate(size) if d]
        k=active[depth%len(active)]
        new=size[:]
        new[k]/=2
        for sign in (-1,1):
            pt=midpoint[:]
            pt[k]+=sign*new[k]
            queue.append((pt,new,depth+1))
    return count
total=0
for p,i,j in itertools.product(range(5),range(2),range(2)):
    n=[certify(p,i,j,u) for u in (0,1)]
    print("chart",p,i,j,"verified rectangles by direction",n)
    total+=sum(n)
print("PASS",total,"boxes, 40 full rectangle covers")
