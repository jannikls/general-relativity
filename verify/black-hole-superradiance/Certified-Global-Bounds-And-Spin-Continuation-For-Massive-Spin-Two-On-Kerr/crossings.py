if not __debug__:
    raise SystemExit("Unoptimized Python required")
"""Exact signs for crossings and symbolic regularity in a smooth principal basis."""
from fractions import Fraction as Q
import re,sys
from pathlib import Path
import sympy as sp
tube=[]
for line in Path('tube.inc').read_text().splitlines():
    l,h,*p=map(Q,re.findall('"([^"]+)"',line))
    tube.append((l,h,p[2::3]))
assert len(tube)==131
def compare(s,n):
    i,lo,hi,p=next((i,l,r,p) for i,(l,r,p) in enumerate(tube) if l<=s<=r)
    t=(2*s-lo-hi)/(hi-lo)
    g=sum(b*t**j for j,b in enumerate(p))
    err=Q(1,10**10)
    def sign(v):
        assert 0<2*v<n
        return (2*v)**2-(1-s)*(n-2*v)**2
    return i, (1 if sign(g-err)>0 else -1 if sign(g+err)<0 else 0)
for n,L,U in [(1,'.9696','.9897'),(2,'.9936','.9977')]:
    a,b=Q(L),Q(U)
    assert compare(a,n)[1]==-1 and compare(b,n)[1]==1
    for _ in range(18):
        c=(a+b)/2
        if compare(c,n)[1]==1:b=c
        elif compare(c,n)[1]==-1:a=c
        else:break
    print(n, 'kappa', L, U, 'refined',a,b,'~',float(a),float(b),'slabs/signs',compare(a,n),compare(b,n))
    assert compare(a,n)[0]==compare(b,n)[0]
# Dimensionless x=Hr, y=-iHa cos(theta), G=g/H. Work with the ingoing
# scalar after extracting exp(int T/D). A=DE+, B=E-, C,D'=angular legs.
x,y,H,j,G,e,b,n=sp.symbols('x y H j G e b n')
D=x*x-2*H*x+j
T=G*(x*x+j)
A=y*y+j
S=x*x-y*y
# Columns in ingoing Carter coordinates (tau+,x,y,psi+).
M=sp.Matrix([[2*x*x,0,y*y/A,y*y/A],[D,-1,0,0],[0,0,1,-1],[2,0,1/A,1/A]])
assert sp.cancel(M.det()+4*S/A)==0 or sp.cancel(M.det()-4*S/A)==0
coords=sp.symbols('v'),x,y,sp.symbols('psi')
# Gram pairs -2 S and 2 S/A. Compute connection in the boosted basis.
metric=sp.zeros(4)
metric[0,1]=metric[1,0]=-2*S
metric[2,3]=metric[3,2]=2*S/A
inv=metric.inv()
I=range(4)
def der(i,f):return M[1,i]*f.diff(x)+M[2,i]*f.diff(y)
from functools import cache
@cache
def bracket(i,k):return (M.inv()*(M[:,k].diff(x)*M[1,i]+M[:,k].diff(y)*M[2,i]-M[:,i].diff(x)*M[1,k]-M[:,i].diff(y)*M[2,k])).applyfunc(sp.cancel)
def br(i,k,l):return (metric[l,:]*bracket(i,k))[0]
def kos(i,k,l):
    return (der(i,metric[k,l])+der(k,metric[l,i])-der(l,metric[i,k])+br(i,k,l)-br(k,l,i)+br(l,i,k))/2
@cache
def conn(i,k,l):return sp.factor(sum(inv[l,h]*kos(i,k,h) for h in I))
F=sp.Function('F')(x); Z=sp.Function('Z')(x); W=sp.Function('W')(y)
p=[1+x,1-x,1+y,1-y]
c=p[1]**2+e
V=[Z*W,(-p[1]*F.diff(x)-F)*W/c]+[F*(p[i]*(s*W.diff(y)+G*W)-W)/(p[i]**2+e) for i,s in [(2,1),(3,-1)]]
def nab(i,k):return der(i,V[k])+[2*T,0,G,G][i]*V[k]-sum(conn(i,k,l)*V[l] for l in I)
for m in [1,2]:
    # x+=H(1+b), j=H^2(1-b^2), g=m*b/(2(1+b))
    xv=H*(1+b)
    sub={x:xv,j:H**2*(1-b*b),G:m*b/(2*H*(1+b))}
    assert sp.cancel(D.subs(sub))==0
    assert sp.cancel((n*D.diff(x)+2*T).subs(sub)-2*b*H*(n+m))==0
    count=0
    for i in I:
        for k in range(i,4):
            # All denominators BEFORE adding terms. Coordinates regular off the axes.
            den=[p[i]+p[k],A,S,c,p[2]**2+e,p[3]**2+e]
            for z in [nab(i,k),nab(k,i)]:
                for term in sp.Add.make_args(sp.expand_mul(z)):
                    d=term.as_numer_denom()[1]
                    den.append(d)
            for d in den:
                r=sp.cancel(d.subs(sub))
                assert r!=0
                # Check that every possible pole is in the allowed list.
                for factor,power in sp.factor_list(d,x,y,H,j,e,G)[1]:
                    assert any(sp.cancel(factor/q).is_number for q in [p[i]+p[k],x-y,x+y,S,A,c,p[2]**2+e,p[3]**2+e]),factor
            count+=1
    print('PASS g=',m,'kappa,',count,'symmetric pairs, horizon divisor 2 b H (n +',m,')')
# p_A=0 on any unboosted affine leg, D_A p_A=1.
P,E,f,u,v=sp.symbols('P E f u v')
w=(P*u-f)/(P**2+E)
assert sp.cancel((w.diff(P)+w.diff(f)*u+w.diff(u)*v)/P-(v-2*w)/(P**2+E))==0
# mixed A2 cancellation after clearing both factors
Qp,a1,a2,a12=sp.symbols('Qp a1 a2 a12')
mix=(Qp*a12-a1)/(Qp**2+E)+(P*a12-a2)/(P**2+E)+2*((P*a1-f)/(P**2+E)-(Qp*a2-f)/(Qp**2+E))/(P-Qp)
assert sp.cancel(mix.subs(Qp,-P))==0
print('PASS removable diagonal and mixed factors')
