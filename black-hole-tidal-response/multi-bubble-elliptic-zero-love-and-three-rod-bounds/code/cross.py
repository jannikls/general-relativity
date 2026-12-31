"""Independent direct prolate operator on physical jets. Only shared data are the rational trials.
The rules below are a convergence check, with no imported ellipse error estimate."""
import sys
import flint
from flint import arb as B, arb_series as Jet, ctx
ctx.prec=int(sys.argv[1])
ctx.threads=1
ctx.cap=5
print("flint",flint.__version__,"bits",ctx.prec,"threads",ctx.threads)
def need(p,msg):
    if not p: raise ValueError(msg)
third=B(1)/3
ends=[B(-1),-third,third,B(1)]
def data(j):
    tab={}
    for line in open("trial%d_5.dat"%j):
        i,p,k,num=map(int,line.split())
        key=(2*i,2*p,k)
        need(key not in tab,"duplicate trial index")
        tab[key]=B(num)/(10**17)
    need(len(tab)==34,"trial dimension")
    return tab
coeff=[data(0),data(1)]
# Compute all required squared half angles directly from the Euclidean scalar product.
def angular(w,y):
    rr=(1-w*w)*(1-y*y)
    axial=[y-e*w for e in ends]
    rad=[(rr+d*d).sqrt() for d in axial]
    def half2(i,j):
        return (1+(rr+axial[i]*axial[j])/(rad[i]*rad[j]))/2
    left,right,center=half2(0,1),half2(2,3),half2(1,2)
    return ((left*right*center/half2(0,3)).sqrt(),
            center*(left*right/(half2(0,2)*half2(1,3))).sqrt())
def near_infinity(y):
    g=angular(Jet([0,1]),y)
    h=1-y*y
    Y=Jet([y,1])
    out=[]
    for j in range(2):
        a=g[j]
        need((a[0]-1).contains(0) and a[1].contains(0) and a[3].contains(0),"reflection")
        c=-(2+4*a[2]/h)/6
        need((c+([B(5)/9,B(13)/27][j])).contains(0),"constant mismatch")
        b=(1-Y*Y)*sum(val*Y**q for (i,q,k),val in coeff[j].items() if i==2)
        # w^2 coefficient of L phi from its x^-2 term, g expansion and x^0 term
        f=2*b[0]+2*h*b[2]-2*y*b[1]-4*b[0]/h-4*(a[2]*c+a[4])
        out.append((c,h*f))
    return out
def jets(x,y,base):
    # Distances measured to the two physical inner endpoints. No analytic U derivative.
    x2=x*x
    v=1-y*y
    dist=[((x2-1)*v+(x*y-e)**2).sqrt() for e in ends[1:3]]
    u=sum(dist)/(2*x)
    radial=[1]+[1/(x2**i) for i in range(1,6)]
    angle=[y**(2*i) for i in range(5)]
    power=[1,u,u*u,u*u*u]
    def field(j):
        return v*(x2+base[j][0]+sum(c*radial[i//2]*angle[p//2]*power[k]
                                for (i,p,k),c in coeff[j].items()))
    return field(0),field(1)
def node(w,y):
    x=1/w
    h=1-y*y
    g=angular(w,y)
    base=near_infinity(y)
    fx=jets(Jet([x,1]),Jet([y]),base)
    fy=jets(Jet([x]),Jet([y,1]),base)
    results=[]
    for j in range(2):
        a,b=fx[j],fy[j]
        need((a[0]-b[0]).contains(0) and g[j]>0,"domain")
        lap=2*((x*x-1)*a[2]+x*a[1]+h*b[2]-y*b[1])
        res=lap-4*g[j]*a[0]/h
        const=base[j][1]
        results.extend([x*x*(a[0]*res-const)-const, x*x*h*res*res/(4*g[j])])
    return results
def integrate(n):
    rule=[((x+1)/2,g/2) for x,g in (B.legendre_p_root(n,j,weight=True) for j in range(n))]
    total=[B(0) for k in range(4)]
    area=B(0)
    # A single squared-coordinate chart over the entire radial range. Duffy split in each y interval.
    for r,gr in rule:
        for v,gv in rule:
            for slope in [-third,2*third]:
                for u,z in [(r,r*v),(r*v,r)]:
                    weight=2*u*r*abs(slope)*gr*gv
                    area+=weight
                    for k,f in enumerate(node(1-u*u,third+slope*z)):
                        total[k]+=weight*f
    need(area.contains(1),"missed chart")
    print("order",n,"nodes",4*n*n,"area",area.str(8))
    out=[v*3/8 for v in total]
    for j in (0,1):
        a,b=out[2*j:2*j+2]
        print(j,"FP",a.str(34),"energy cap",b.str(34),"sum",(a+b).str(34))
        need(b>0,"energy sign")
    return out
runs=[integrate(int(n)) for n in sys.argv[2:]]
for x,y in zip(runs[-2],runs[-1]):
    need(abs(x-y)<B("1e-17"),"refinement")
for j,(lo,hi) in enumerate([(147681155,147681220),(454789899,454790060)]):
    a,b=runs[-1][2*j:2*j+2]
    need(a*10**11>lo and (a+b)*10**11<hi,"bracket mismatch")
print("PASS direct operator, refinement and strict brackets (discretization diagnostic)")
