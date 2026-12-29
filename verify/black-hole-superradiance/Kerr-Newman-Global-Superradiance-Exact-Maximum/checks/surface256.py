if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Interval tensor audit. Differentiate in coefficient space before bounding real cells."""
if not __debug__: raise RuntimeError("Run with Python assertions enabled")
from nodes256 import rows, sizes
from disks256 import R,ctx,r0,zero
from flint import arb_mat
from itertools import product
from math import prod,comb
from functools import lru_cache
import sys
assert ctx.prec>=256
q=tuple(map(R,('2.2','2.8','21')))
mid=tuple(map(R,('.082','.4489','.001')))
scale=tuple(map(R,('.01','.0035','.001')))
def change_basis():
    data={(i//352,(i//11)%32,i%11):R((y+50)//100)/10**20 for i,x,y in rows()}
    for n in sizes:
        ij=sorted(set(k[1:] for k in data))
        # Invert the evaluation matrix. No floating-point DCT.
        evals=arb_mat([[(R((2*t+1)*i)/(2*n)).cos_pi() for i in range(n)] for t in range(n)])
        a=evals.solve(arb_mat([[data[t,*k] for k in ij] for t in range(n)]))
        data={(*k,i):a[i,h] for i in range(n) for h,k in enumerate(ij)}
    return data
@lru_cache(None)
def geom(l,k,start,which):
    # sum_{i >= start} i^k q^-i via finite differences and the geometric sum.
    z=1/(q[l] if which else R(6)/5)
    v=[(i+start)**k for i in range(k+1)]
    s=R(0)
    for degree in range(k+1):
        s+=v[0]*z**degree/(1-z)**(degree+1)
        v=[b-a for a,b in zip(v,v[1:])]
    return s*z**start
def tail(weights,N=sizes,which=True):
    # Disjoint first-exceeded-axis sets, weighted twice to pay for aliasing.
    def moment(j,l):
        a=geom(l,weights[l],0,which)
        b=geom(l,weights[l],N[l],which)
        return a-b if l<j else b if l==j else a
    return 16*r0*sum(prod(moment(j,l) for l in range(3)) for j in range(3))
def diff(d,j):
    result={}
    for k,v in d.items():
        for i in range(k[j]-1,-1,-2):
            key=k[:j]+(i,)+k[j+1:]
            result[key]=result.get(key,zero)+k[j]*(2 if i else 1)*v
    return result
def calc(full):
    kept={k:a for k,a in full.items() if abs(a)>R('4e-22')}
    print('terms',len(kept))
    data={}
    for code in ('','x','y','z','xx','xy','yy','xz','yz','zz'):
        der=tuple(code.count(x) for x in 'xyz')
        mixed=(code in ('xy','xz','yz'))
        # For use at |x|<=.92, |y|<=.25. At the endpoints of z use Markov.
        weights=tuple((d if (mixed or d==2) and i!=2 else 2*d) for i,d in enumerate(der))
        cost=R(1)
        for i,r in enumerate(map(R,('.92','.25'))):
            if der[i]==2:cost*=1/(1-r*r)+r/(1-r*r)**R('1.5')
            if mixed and der[i]:cost/= (1-r*r).sqrt()
        if code=='zz':cost/=3
        def weight(k):return prod(i**j for i,j in zip(k,weights))
        noise=(R(8)*prod(sum(k**(2*w) for k in range(n)) for n,w in zip(sizes,weights))).sqrt()*R('2e-20')
        small=sum(abs(a)*weight(k) for k,a in full.items() if k not in kept)
        factor=prod(s**i for s,i in zip(scale,der))
        error=(cost*(tail(weights)+noise+small)/factor).upper()
        p=kept
        for axis in code:p=diff(p,'xyz'.index(axis))
        data[code]=({k:a/factor for k,a in p.items()},error)
        print(code or 'value','error <=',error.str(9))
    return data
def basis(x,n):
    # T_i at center, plus a Lipschitz bound, intersected with recurrence and [-1,1].
    z=R(0,1)
    w=[R(1),x.intersection(z)]
    y=x.mid().max(R(-1)).min(R(1))
    a,b=R(1),y
    for i in range(2,n):
        a,b=b,2*y*b-a
        lip=b+R(0,x.rad()*i*i)
        w.append((2*x*w[-1]-w[-2]).intersection(z).intersection(lip))
    return w
def evaluate(t,coords,want):
    xyz=[basis((x-m)/s,n) for x,m,s,n in zip(coords,mid,scale,sizes)]
    x,y,z=xyz
    terms={}
    for code in want:
        p,err=t[code]
        terms[code]=sum((v*x[i]*y[j]*z[k] for (i,j,k),v in p.items()),R(0,err))
    return terms
def cell(t,b,u,c,whole=False):
    a2=1-b*b-c
    assert a2>0 and abs((b-mid[0])/scale[0])<R('.92') and abs((u-mid[1])/scale[1])<R('.25')
    y=evaluate(t,(b,u,c),['x','z','xx','xy','yy']+(['xz','yz','zz'] if whole else []))
    A=y['xx']-(1/b+b/a2)*y['x']
    B=y['xy']
    D=y['yy']
    v=y['z']-y['x']/(2*b)
    dx=A+R('1e-7')
    det=dx*(D+R('1e-7'))-B*B
    if whole:
        C=y['xz']-y['x']/(2*a2)
        E=y['yz']
        F=y['zz']-y['x']/(4*b*a2)
        # LDL of the congruent 3 x 3 matrix. The sign of the last pivot determines inertia.
        assert A<0 and D-B*B/A<0
        return F-C*C/A-(E-B*C/A)**2/(D-B*B/A)
    return v,dx,det
def divide(x,y,n):
    a,b=R(x),R(y)
    return [a+(b-a)*i/n for i in range(n+1)]
def basin(t):
    old=cell(t,R('.083375'),R('.449625'),zero)[0]
    print('old corner fixed a',old.str(14))
    assert old>R('8e-8')

    p,e=t['z']
    ceiling=p[0,0,0]+sum(abs(v) for k,v in p.items() if k!=(0,0,0))+e
    assert ceiling<R('-3.1572e-7')
    print('global fixed b upper',ceiling.str(12))
    count=0
    worst=R('-1')
    slope=R('-1')
    least=R(1)
    def visit(r,n=0):
        nonlocal count,worst,slope,least
        box=[a.union(b) for a,b in r]
        v,A,det=cell(t,*box)
        if v<R('-2e-8') and A<0 and det>0:
            count+=1
            worst=worst.max(A.upper())
            slope=slope.max(v.upper())
            least=least.min(det.lower())
            return
        assert n<16,(r,v,A,det)
        i=n%3
        x,y=r[i]
        m=(x+y)/2
        for ij in [(x,m),(m,y)]:visit(r[:i]+(ij,)+r[i+1:],n+1)
    grid=[divide('.0729','.0825',12),divide('.44825','.44960',6),divide('0','.001',4)]
    for box in product(*(zip(a,a[1:]) for a in grid)):visit(box)
    assert count==288 and slope<R('-5.94e-8') and worst<R('-9.38e-6') and least>R('2.61e-10')
    print('PASS 288 starting cells,',count,'certified cells including all faces')
    print('fixed a upper',slope.str(13),'K11+1e-7 upper',worst.str(10),'det(K+1e-7 I) lower',least.str(10))
    assert R('.0795')**2-R('.001')>R('.0729')**2
    # In addition to the complete gap box check, sample each actual constant-spin face.
    num=0
    for g,u,c in product(divide('.0795','.0825',5),grid[1],grid[2]):
        v,A,d=cell(t,(g*g-c).sqrt(),u,c)
        assert v<R('-2e-8') and A<0 and d>0
        num+=1
    print('PASS physical samples',num)
def full_test(t):
    # Test the stronger claim in physical cells parameterized by k=sqrt(1-a^2).
    # All intervals retained here are subsets of the real basin.
    gr=[divide('.0795','.0825',12),divide('.44825','.44960',6),divide('0','.001',8)]
    signs=[0,0,0]
    for r in product(*(zip(a,a[1:]) for a in gr)):
        k,u,c=[a.union(b) for a,b in r]
        b=(k*k-c).sqrt()
        piv=cell(t,b,u,c,True)
        signs[0 if piv<0 else 1 if piv>0 else 2]+=1
    print('full 3x3 interval LDL negative, indefinite, undecided',signs)
    print('Use directions256.py for a decisive positive curvature test.')
def face(t):
    # Taylor bound using independent first and second partial enclosures on real cells.
    p,e=t['']
    x,y=mid[:2]
    leaf=[0,0]
    def visit(a,b,h,k,n):
        if a-h>R('.0795') and a+h<R('.0825') and b-k>R('.44825') and b+k<R('.44960'):
            leaf[0]+=1
            return
        v=evaluate(t,(a,b,zero),[''])['']
        # Outside the peak box X and Y can be endpoints. Use only global first derivative errors.
        g=evaluate(t,(a+R(0,h),b+R(0,k),zero),['x','y'])
        if v+abs(g['x'])*h+abs(g['y'])*k<R('1.72440400089e-7')-R('1e-13'):
            leaf[1]+=1
            return
        assert n<14
        for j,l in product([-1,1],repeat=2):visit(a+j*h/2,b+l*k/2,h/2,k/2,n+1)
    visit(x,y,*scale[:2],0)
    assert leaf==[32,281]
    print('PASS independent real face partition interior, exterior',*leaf)
if __name__=='__main__':
    print('prec',ctx.prec)
    for N in [sizes,(256,)*3]:
        print('rho=6/5',N,'value tail',tail((0,0,0),N,False).str(12),'max weighted',
              max(tail(w,N,False) for w in [(2,0,0),(0,2,0),(0,0,2)]).str(12))
    assert tail((0,0,0),sizes,False)<R('.119')
    assert tail((0,0,0),(256,)*3,False)<R('1.4e-20')
    assert all(tail(w,(256,)*3,False)<R('3.2e-16') for w in [(2,0,0),(0,2,0),(0,0,2)])
    assert tail((0,0,0))<R('1.428e-16')
    print('production ellipses value alias bound',tail((0,0,0)).str(12))
    t=calc(change_basis())
    assert t[''][1]<R('1.504e-16')
    basin(t)
    face(t)
    full_test(t)
