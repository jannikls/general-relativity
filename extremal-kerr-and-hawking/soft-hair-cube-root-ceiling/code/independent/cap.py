"""Cap cost via Bernstein coefficients on bisected intervals, separate slope optimization."""
from pathlib import Path
from flint import arb as R, ctx
from math import comb, factorial, exp, expm1
ctx.prec=220
p=R.pi()
energy,*B=[list(map(R,line.split())) for line in (Path(__file__).resolve().parents[1]/'cert/cap/basis.txt').read_text().splitlines()]
U=[]
for vec in zip(*B):
    for u in U:
        t=sum(x*y for x,y in zip(vec,u))
        vec=[x-t*y for x,y in zip(vec,u)]
    norm=sum(x*x for x in vec).sqrt()
    assert norm>R('.99')
    U.append([x/norm for x in vec])
assert min(energy)>R('1.5') and max(energy)<80
fact=[R(factorial(i)) for i in range(61)]
def poly(d):
    a=[R(0)]*121
    for i in range(61):
        a[2*i]=(1-R('1e-8'))/fact[i]
        if i:a[2*i-1]=-80/fact[i]
    for e,u in zip(d,U):
        ys=[x/f.sqrt() for x,f in zip(u,fact[1:])]
        for i,x in enumerate(ys):
            for j,y in enumerate(ys):
                a[i+j+1]+=(80-e)*x*y
    return a
def certify(b,depth=0):
    if min(b)>0:return 1
    assert depth<18
    left=[b[0]];right=[b[-1]]
    while len(b)>1:
        b=[(u+v)/2 for u,v in zip(b,b[1:])]
        left.append(b[0]);right.append(b[-1])
    return certify(left,depth+1)+certify(right[::-1],depth+1)
a=poly(energy)
bern=[sum(a[k]*4**k*comb(j,k)/comb(120,k) for k in range(j+1)) for j in range(121)]
print('Bernstein leaves',certify(bern))
mut=poly([R('2.1')]+energy[1:])
def probe(z):
    y=R(0)
    for c in mut[::-1]:y=y*z+c
    return y
for j in range(1,401):
    if probe(R(j)/100)<0:
        print('REJECT increased energy at',j,'/100',probe(R(j)/100));break
else:raise AssertionError
assert R(243)*16**61/(8*factorial(61))<R('1e-8')
n=(R(2).sqrt()-1)/2
w=((1+n)*(1+n).log()-n*n.log()).exp()
assert w<R('1.74')
# Choose a positive slope by minimizing the integrated affine cost on each bin.
costs=list(map(float,energy))
def choose(m):
    l,r=0.,64.
    for _ in range(62):
        v=(l+r)/2
        q=-1/expm1(-v)
        z=exp(-80*v); g=float(w)*exp(-4*v)
        phi=-m+49*z*(80-m)+q*(z*(79+q-m)+g*(3+q-m))
        phi+=sum((e-m)*exp(-v*e) for e in costs)
        if phi>0:l=v
        else:r=v
    return R(r)
S=R(0)
for i in range(-6144,3840):
    l=(R(i)/384).exp();r=(R(i+1)/384).exp()
    width=(1/l**2-1/r**2)/2
    beta=choose(float((r-l)/width))
    assert beta>0
    q=1/(1-(-beta).exp())
    Z=1+sum((-e*beta).exp() for e in energy)+(49+q)*(-80*beta).exp()+w*q*(-4*beta).exp()
    S+=beta*(r-l)+Z.log()*width
D=8*p*144/105
K=R(16).root(3)*D/(8*p*p*(R(2)/7))*((2*p/5)**2/D).root(3)
S+=151*R(-16).exp()+(R('32.5')+R(100).log())*R(-20).exp()/2
print('K',K,'cost',S,'U (fresh slope choice)',K*S)
assert K*S<R('6.185311182')
print('Cap finite remainder numerator',168+R(27)/4*R(10**14).log()*(2+3*R(10**14).log()))
