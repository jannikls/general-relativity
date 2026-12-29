import local
from cases import cases
from pathlib import Path
"""Cone projections and a posteriori estimates for enclose.cpp."""
import sympy as S
from flint import arb, acb
k,L=S.symbols('k L')
q=k*k
beta=1-q
g=1+q
z,s=S.symbols('z s')
h,c,t,f,p,w,j,v,m=Y=S.symbols('h c t f p w j v m')
d=1-z
C=beta-s
G=g-d*(h+k)**2
B=2-G
H=z*k+(z-G)*h
M=G*(h*h-G+1)
U=G*(L*(L-2)*c/4+(L/2+1)*m)-L/2*(j+4*w)
V=U-G*v
W=d*p-v*H/C
E=z*(1+s)-G
N=(z*s+L*G)*f-L*h*w-U*h+(v*((z*(k+h)**2-beta+s)*H+z*B*(k+h)-M*h)+V*H)/C
F=S.Matrix([H,d*t,E*t+z*s*c+2*j+4*w-2*G*m,W,E*p+N,d*(B*w+j),
 G*(d*((L/2-1)*t-2*m+4*h*f)+2*h*W)-d*(G+1-h*h)*j,d*V,2*h*W])
A=s-q
def calc(expr,values):
    # No generated floating-point constants
    memo=dict(values)
    def val(x):
        if x not in memo:
            if x.is_Rational:a=arb(int(x.p))/int(x.q)
            elif x.is_Add:a=sum(val(t) for t in x.args)
            elif x.is_Mul:
                a=arb(1)
                for term in x.args:a=a*val(term)
            elif x.is_Pow and x.exp.is_Integer:
                a=arb(1)
                for i in range(abs(int(x.exp))):a=a*val(x.base)
                if x.exp<0:a=1/a
            else:raise ValueError(x)
            memo[x]=a
        return memo[x]
    return [val(x) for x in expr]
def ball(r):return arb(0,r)
frozen=S.Matrix([c,w,v,f+v*h/C,m+v*h*h/C,j-g*m])
F0=F.subs(z,1)
T=S.Symbol('T')
# Transport along the frozen cone flow. Coefficients in ordinary powers of h.
ff,mm,jj=S.symbols('ff mm jj')
leaf={f:ff-v*h/C,m:mm-v*h**2/C,j:jj+g*(mm-v*h**2/C)}
poly=S.Poly(S.cancel(N.subs(z,1).xreplace(leaf)),h)
def projection():
    # left eigenpoly: (A+iq) b_i = A N_i + k(i+1)b_(i+1)
    nxt=S.Integer(0)
    out=A*p
    for i in reversed(range(4)):
        prev=nxt
        nxt=(A*poly.nth(i)+k*(i+1)*prev)/(A+i*q)
        assert S.cancel((A+i*q)*nxt-k*(i+1)*prev-A*poly.nth(i))==0
        out+=nxt*h**i
    return S.Matrix([out.xreplace(dict(zip([ff,mm,jj],list(frozen)[3:]))), A*t+s*c+2*(j-g*m)+4*w])
rows=projection()
def identities():
    assert poly.degree()==3
    assert all(S.cancel(a)==0 for a in frozen.jacobian(Y)*F0)
    assert S.cancel((rows.jacobian(Y)[1,:]*F0)[0]-A*rows[1])==0
    M0=(F/(d*B)).jacobian(Y).subs(dict.fromkeys([z,*Y],0))
    n=S.Symbol('n')
    assert S.cancel(M0.charpoly(n).as_expr()-(n*(n+1)-L)**2*(n+1)**3*n**2)==0
    for a,b in [(1,0),(0,1)]:
        seed=S.Matrix([0,b,n*b,a,n*a,n*b/2,n*(n-1)*b/2,-n*(n+1)*b/2,0])
        assert all(S.cancel(e)==0 for e in M0.subs(L,n*(n+1))*seed-n*seed)
    print("Center indicial polynomial, both seeds, frozen rows and cone eigenpolynomial PASS")
def start():
    r=arb(3)/64
    b0=acb(ball(r),ball(r))
    vals={**dict.fromkeys(Y,b0),s:acb(arb('0.06 +/- 0.06')),z:b0/6,
          L:acb(arb('13 +/- 7')),k:acb(arb('0.25 +/- 0.25'))}
    for l in [2,3,4]:
        scales=[1,1,l,1,l,l,l*l,l*l,1]
        vals.update({x:b0*a for x,a in zip(Y,scales)})
        vals[L]=acb(l*(l+1))
        bound=[]
        for n in [4,8,16,32,64,100,256,1024,4096,16384]:
            vals[k]=acb(1/arb(n).sqrt())
            # z rectangular radius rounded outward
            vals[z]=acb(ball(arb(1)/128),ball(arb(1)/128))
            bound.extend(a.abs_upper()/b for a,b in zip(calc(F/(d*B),vals),scales))
        print('Center majorant',l,max(bound).str(6))
        assert max(bound)<arb(7)/2
R=F/(z*B)
diffR=R.diff(z)
grad=[list(S.Matrix([a]).jacobian(Y)) for a in [*frozen,*rows]]
forcing=[e.subs(z,1) for e in (F[2]-E*t,F[4]-E*p)]
def records(data,mode):
    # Reject incomplete stdout before any certificate arithmetic.
    assert data.endswith('\n')
    lines=data.splitlines()
    def fields(line,n):
        values=line.split('|')
        assert len(values)==n and all(arb(x).is_finite() for x in values)
        return values
    if mode=='pair':
        assert len(lines)==2
        for line in lines:fields(line,5)
        return lines
    assert len(lines)>=19
    version,count=lines[-19].split()
    assert version=='3.6.0' and count.isdecimal() and int(count)>0
    assert all(arb(x).is_finite() for x in lines[-18:])
    if mode=='profile':
        assert len(lines)==19+2*(int(count)+1)
        left=arb(0)
        for cover,sample in zip(lines[:-19:2],lines[1:-19:2],strict=True):
            assert cover.startswith('cover|')
            span=arb(fields(cover[6:],3)[0])
            right=arb(fields(sample,5)[0])
            assert left<right and span.overlaps(left) and span.overlaps(right)
            left=right
        assert left.overlaps(1-arb(lines[-18]))
    else:
        assert mode=='end' and len(lines)==19
    return lines
def end(n,l,label,lam):
    lines=records(Path(f'balls/{n}_{l}_{label}.ball').read_text(),'end')
    assert lines[0].split()[0]=='3.6.0' and len(lines)==19
    D,H0,*a=map(arb,lines[1:])
    eps=arb(2)**-112
    K=1/arb(n).sqrt()
    Q=arb(1)/n
    I=1/(1-Q-lam)
    assert 0<D<eps and 0<lam<Q and I>0 and 0<H0<2/K
    vals={k:K,s:lam,L:arb(l*(l+1))}
    data=[{**vals,**dict(zip(Y,[H0,*col]))} for col in (a[:8],a[8:])]
    # one unit of slack on the six first integrals
    bounds=[max(x.abs_upper(),y.abs_upper())+2 for x,y in zip(*(calc(frozen,o) for o in data))]
    bc,bw,bv,bf,bm,bj=bounds
    bh=2/K
    bf+=bv*bh*I
    bm+=bv*bh**2*I
    bj+=(1+Q)*bm
    tube={**vals,z:1+ball(eps),**dict(zip(Y,map(ball,[bh,bc,1,bf,1,bw,bj,bv,bm])))}
    for var,force in zip((t,p),calc(forcing,tube)):
        bound=2*(1+force.abs_upper())/(Q-lam)
        assert all(abs(o[var])<bound for o in data)
        tube[var]=ball(bound)
    diff=[e.abs_upper() for e in calc(diffR,tube)]
    costs=[sum(x.abs_upper()*b for x,b in zip(calc(row,tube),diff)) for row in grad]
    assert diff[0]*eps<K/2 and all(x*eps<1 for x in costs[:6]+[diff[2],diff[4]])
    errors=[2*eps*b for b in costs[6:]]
    cols=[[x+ball(e) for x,e in zip(calc(rows,o),errors)] for o in data]
    det=cols[0][0]*cols[1][1]-cols[0][1]*cols[1][0]
    return det,cols,errors
if __name__=='__main__':
    identities()
    start()
    for n,l,mid,rad in cases():
        for label,x in [('lo',mid-rad),('hi',mid+rad)]:
            det,cols,err=end(n,l,label,arb(str(x)))
            print(n,l,label,det.str(7),err[0].str(3),flush=True)
