"""Reconstruct the disk witness from the alphabet alone."""
import flint
from flint import arb as R,acb as C,arb_mat as Mat,acb_mat as CM,ctx
from itertools import product
assert __debug__
ctx.prec=288
ctx.threads=1
print(flint.__version__,ctx.prec,ctx.threads)
xy=[(0,0)]+sorted([(x,y) for x,y in product(range(-6,7),repeat=2)
    if x*x+y*y<49 and ((x+y)%2 or (y,x)>(0,0))],key=lambda t: (t[0]**2+t[1]**2,t))
def entry(i,j):
    x,y=i; u,v=j
    r=(x-u)**2+(y-v)**2
    t=R((49-x*x-y*y)*(49-u*u-v*v))/49
    return (t+(r*(r/(r+t)).log() if r else 0))/(16*R.pi())
assert len(xy)==111
G=Mat([[entry(i,j) for j in xy] for i in xy])
X=G.inv()
d=(1/X[0,0]).sqrt()
print('disk',len(xy),d.str(30))
def entropy(a,trace):
    roots=CM(a).eig()
    assert all(r.imag.contains(0) and r.real>0 for r in roots)
    assert (sum(roots).real-trace).contains(0)
    return sum(-r.real*r.real.log() for r in roots)
law={};A=M=E=R(0)
for line in open('new.txt'):
    j,k,n,*seq=line.split();j=int(j)
    z=[R(x) for x in seq[::2]]
    w=[R(x) for x in seq[1::2]]
    assert int(n)==len(w)==len(z) and k=='0' and min(w)>0 and j not in law
    p=[v/sum(w) for v in w]
    mean=sum(v*u for v,u in zip(z,p))
    variance=sum(v*v*u for v,u in zip(z,p))-mean*mean
    gram=Mat([[(p[i]*p[k]).sqrt()*(-(u-v)*(u-v)/2).exp() for k,v in enumerate(z)] for i,u in enumerate(z)])
    print("reading",j,gram[1,1].str(10));assert all(t.is_finite() for t in gram.entries())
    H=entropy(gram,R(1))
    law[j]=(z,p,variance,gram,H)
    den=R(2)**(j-1)
    A+=den*H; M+=den*mean*(2*den).sqrt()/d
assert sorted(law)==list(range(-17,11))
print('clean',A.str(27),'mass',M.str(27))
def depth(x,y):
    i=0
    while i<6 and (x-y)%2==0:
        i+=1;x,y=(x+y)//2,(y-x)//2
    return i
def expi(x):return C(0,x).exp()
dt=R(7)/12
tau=(R('3.5')/R(2).sqrt()).erf()
def cdfdif(a,b):
    # Gaussian window integral for two shifted amplitudes
    left=(dt*(a+b)-7)/2
    return ((left/R(2).sqrt()).erfc()-((left+dt)/R(2).sqrt()).erfc())/2*(-(dt*(a-b))**2/8).exp()
window=[[cdfdif(a,b) for b in range(12)] for a in range(12)]
def increment(j,u,v):
    z,p,_,gram,h0=law[j]; n=len(z)
    alpha=R('.8 .8 1 1.3 1.8 2 2.5 4 6 8 10'.split()[j])
    take={i:depth(u+x,v+y) for i,(x,y) in enumerate(xy) if i}
    ids=[i for i in take if take[i]<6]
    Q=Mat([[X[i,k]+(4*alpha*X[0,0]*law[j-take[i]][2]/2**take[i] if i==k else 0)
             for k in ids] for i in ids])
    sol=Q.solve(Mat([[-X[i,0]] for i in ids]))
    w=Mat(111,1)
    for k,i in enumerate(ids):
        if abs(sol[k,0])>R('.0005'):w[i,0]=sol[k,0]
        else: assert abs(sol[k,0])<R('.0005')
    w[0,0]=-(X*w)[0,0]/X[0,0]
    assert (X*w)[0,0].contains(0)
    g=d*(w.transpose()*X*w)[0,0].sqrt()
    assert g>0 and w[0,0]>0
    chars=[C(1) for _ in range(12)]
    for i in ids:
        if w[i,0]==0:continue
        vals,probs=law[j-take[i]][:2]
        t=dt*w[i,0]/(g*R(2**take[i]).sqrt())
        phases=[expi(t*r) for r in vals]
        for k in range(1,12):chars[k]*=sum(a*b**k for a,b in zip(probs,phases))
    P=CM([[window[a][b]*(chars[a-b] if a>=b else chars[b-a].conjugate())
           for b in range(12)] for a in range(12)])
    # Nonzero spectrum of (G tensor I) blockdiag(D_i P D_i*) by cycling the synthesis map.
    mod=[[expi(dt*w[0,0]*r*k/g) for k in range(-11,12)] for r in z]
    mix=CM(12*n,12*n)
    for k,a,b in product(range(n),range(12),range(12)):
        e=P[a,b]*mod[k][11+a-b]
        for i in range(n): mix[a*n+i,b*n+k]=gram[i,k]*e
    if n==2:
        # Give the near-vacuum binary layers an orthonormal clean basis.
        # Weighted coherent vectors are (r,0) and (u,v).
        r=gram[0,0].sqrt(); u=gram[0,1]/r; v=(gram[1,1]-u*u).sqrt()
        for a,b in product(range(12),repeat=2):
            first=P[a,b]*mod[0][11+a-b]
            second=P[a,b]*mod[1][11+a-b]
            mix[2*a,2*b]=first*r*r+second*u*u
            mix[2*a+1,2*b]=mix[2*a,2*b+1]=second*u*v
            mix[2*a+1,2*b+1]=second*v*v
    gain=entropy(mix,tau)-tau*h0-entropy(P,tau)
    assert gain>0
    return gain
for j in reversed(range(11)):
    inc=[increment(j,u,v) for u,v in product(range(8),repeat=2) if (u+v)%2]
    bonus=R(2)**(j-6)*sum(inc)
    print('layer',j,len(inc),'min',min(inc).str(14),'extra',bonus.str(25))
    E+=bonus
score=(A+E)*(16/M**2).root(3)
print('extra',E.str(30),'total',(A+E).str(30),'coefficient',score)
assert R('1.53795419343387856')<score<R('1.53795419343387857')
assert A*(16/M**2).root(3)<R('1.53795')
print('PASS 352 increments; clean alone insufficient; 1.537955 exceeds witness')
