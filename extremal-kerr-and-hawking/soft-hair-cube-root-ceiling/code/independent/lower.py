"""Rebuild real disk evaluations, then the actual Hermitian hit state in a clean-mode basis."""
from flint import arb as R, arb_mat, acb, acb_mat, ctx
from pathlib import Path
base=Path(__file__).resolve().parents[1]/"cert"
import itertools, math
ctx.prec=288
def disk(radius,tri=False,coset=1):
    def norm(x,y): return x*x+y*y+int(tri)*x*y
    def allowed(x,y):
        c=(coset+x-y)%(2+tri)
        return radius==5 or c<coset or (c==coset and (y,x)>(0,0))
    points=[(0,0)]+[(x,y) for y,x in itertools.product(range(-9,10),repeat=2) if 0<norm(x,y)<radius**2 and allowed(x,y)]
    def green(o,p):
        x,y=o;u,v=p
        a=norm(x-u,y-v)
        b=R(radius**2-norm(x,y))*(radius**2-norm(u,v))/radius**2
        return (b-a*(1+b/a).log() if a else b)/(16*R.pi())
    G=arb_mat([[green(o,p) for p in points] for o in points])
    X=G.inv()
    d=1/X[0,0].sqrt()
    assert len(points)==(69 if radius==5 else (139 if coset==2 else 85) if tri else 111)
    print('disk',radius,coset,len(points),d.str(36),flush=True)
    return points,X,d
def H(A,t):
    assert A[0,1].is_finite(),A[0,1]
    e=acb_mat(A).eig()
    assert all(0 in x.imag and x.real>0 for x in e) and (sum(e).real-t).contains(0)
    return -sum(x.real*x.real.log() for x in e)
def loadrows(variant,tri):
    fname='tri.txt' if tri else 'new.txt' if variant!=3 else 'alphabet.txt'
    D={}
    for line in (base/{5:'coupled',4:'poisson',3:'cap'}[variant]/fname).read_text().splitlines():
        toks=line.split()
        if variant==3:toks.insert(1,'0')
        j,k,n=map(int,toks[:3])
        z=list(map(R,toks[3::2])); w=list(map(R,toks[4::2]))
        assert len(w)==len(z)==n and z[0]==0 and all(a<b for a,b in zip(z,z[1:])) and min(w)>0
        p=[x/sum(w) for x in w]
        m=sum(x*y for x,y in zip(z,p))
        var=sum((x-m)*(x-m)*y for x,y in zip(z,p))
        G=arb_mat([[(p[i]*p[jj]).sqrt()*(-((u-v)*(u-v))/2).exp() for jj,v in enumerate(z)] for i,u in enumerate(z)])
        assert (j,k) not in D
        D[j,k]=z,p,m,var,G,H(G,1)
    return D
def val(x,y):
    # (1+i)^(2m) divides iff both coords are multiples of 2^m
    for m in range(3):
        if (x+y)%2: return 2*m
        if x%2: return 2*m+1
        x//=2;y//=2
    return 6
def phases(x): return acb(0,x).exp()
def bonus(variant,geom,D,j,o,cap):
    points,X,d=geom
    z,p,_,_,G,H0=D[j,0]
    ids=[(i,k) for i,(x,y) in enumerate(points) if i and (k:=val(x+o[0],y+o[1]))<cap]
    B=arb_mat([[X[i,r] for r,_ in ids] for i,_ in ids])
    v=arb_mat([[X[i,0]] for i,_ in ids])
    alpha=R(['.8','.8','1','1.3','1.8','2','2.5','4','6','8','10'][j]) if variant==5 else R(1)
    mat=arb_mat(B)
    for i,(_,k) in enumerate(ids):mat[i,i]+=4*alpha*D[j-k,0][3]/(2**k*d*d)
    w=mat.solve(-v)
    for i in range(len(ids)):
        if abs(w[i,0])<R('0.0005'):w[i,0]=0
        else: assert abs(w[i,0])>R('0.0005')
    v0=(v.transpose()*w)[0,0]
    b=(w.transpose()*B*w)[0,0]
    q=b-d*d*v0*v0
    assert q>0 and v0<0
    g=d*(q if variant==5 else b).sqrt()
    a=-v0*d*d/g
    N,width=(12,7) if variant==5 else (8,6)
    step=R(width)/N
    t=(R(width)/2/R(2).sqrt()).erf()
    def phi(r):
        prod=acb(1)
        for i,(_,k) in enumerate(ids):
            if w[i,0]==0:continue
            u,prob=D[j-k,0][:2]
            s=r*step*w[i,0]/g/R(2**k).sqrt()
            prod*=sum(y*phases(x*s) for x,y in zip(u,prob))
        return prod
    char={i:phi(i) for i in range(N)}
    def hit(f,l):
        x=(step*(f+l)-width)/2
        mass=(((x+step)/R(2).sqrt()).erf()-(x/R(2).sqrt()).erf())/2
        return (char[f-l] if f>=l else char[l-f].conjugate())*mass*(-((f-l)*step)*((f-l)*step)/8).exp()
    P=acb_mat([[hit(f,l) for l in range(N)] for f in range(N)])
    # G = L L^T. Row i of L realizes sqrt(p_i)|z_i>.
    n=len(z); L=arb_mat(n,n)
    for i in range(n):
        for r in range(i+1):
            rem=G[i,r]-sum(L[i,u]*L[r,u] for u in range(r))
            L[i,r]=rem.sqrt() if i==r else rem/L[r,r]
    # Build mixture of tensor products directly. Use phase differences by register offset.
    mix=acb_mat(n*N,n*N)
    for off in range(1-N,N):
        coeff=acb_mat([[L[i,r]*phases(step*off*a*z[i]) for r in range(n)] for i in range(n)])
        block=acb_mat(L.transpose())*coeff
        for f in range(max(0,off),min(N,N+off)):
            l=f-off
            for r,s in itertools.product(range(n),repeat=2):
                mix[r*N+f,s*N+l]=P[f,l]*block[r,s]
    inc=H(mix,t)-H(P,t)-t*H0
    assert inc>0
    return inc
def run(variant,tri=False):
    print({5:'coupled',4:'poisson',3:'cap'}[variant],'triangular',tri,ctx.prec,flush=True)
    geo=[disk(5)] if variant==3 else [disk(7,True,i) for i in [2,1]] if tri else [disk(7)]
    data=loadrows(variant,tri)
    M=A=E=R(0)
    print('rows',len(data))
    for (j,k),(z,p,m,var,G,h0) in data.items():
        h=(R(2+tri)**(-j)).sqrt()
        density=(2/R(3).sqrt()/3 if tri else R(1)/2)/h**2
        M+=density*m/(h*geo[k][2]); A+=density*h0
        if not tri and variant in [4,5] and 0<=j<=(10 if variant==5 else 6):
            size=8 if variant==5 else 4
            vals=[bonus(variant,geo[k],data,j,o,6 if variant==5 else 4) for o in itertools.product(range(size),repeat=2) if sum(o)%2]
            extra=density*sum(vals)/len(vals)
            print('layer',j,len(vals),'min',min(vals).str(14),'gain',extra.str(32),flush=True)
            E+=extra
    score=(A+E)*(16/M**2).root(3)
    print('M',M,'clean',A,'extra',E,'total',A+E,'coefficient',score,flush=True)
    lower=R('1.34550451' if tri else {3:'1.33862654',4:'1.4163538',5:'1.5379541'}[variant])
    assert score>lower and score<lower+R('1e-7')
    if variant>=4 and not tri:
        budget=R('1.02e45')/R('.98').sqrt()
        side=(budget/M).root(3)-10**6
        assert M*side*(side+10**5)**2<budget
        finite=((A+E)*(side-10**5)**2-R('1e-48'))/(budget**2/16).root(3)
        print('finite score after rounding',finite)
        assert finite>lower
        if variant==5:
            assert score<R('1.537955') and A*(16/M**2).root(3)<lower
            print('REJECT increased lower 1.537955 and missing register at original bound')
if __name__=='__main__':
    run(5);run(4);run(4,True);run(3)
