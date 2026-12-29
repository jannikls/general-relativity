if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
from run import *
@cache(None)
def integral(b,i,h):
    # finite part divided by pi, basis 1,pi^2, int x cot x /pi
    assert (b,i%2,h) in [(0,0,0),(0,0,2),(1,1,1),(1,1,3)],(b,i,h)
    if b:
        if i==-1:assert h==1;return (0,0,1)
        return tuple((Q(j==(h-1)//2,2**h)-h*p)/(i+1) for j,p in enumerate(integral(0,i+1,h-1)))
    if i==0:return (Q(1,2),0,0) if not h else (0,Q(1,24),0)
    if i>0:
        u=integral(0,i-2,h)
        v=integral(1,i-1,1) if h else [0]*3
        return tuple((Q(i-1)*a+h*d)/i for a,d in zip(u,v))
    u=integral(0,i+2,h)
    v=integral(1,i+1,1) if h else [0]*3
    return tuple((Q(i+2)*a-h*d)/(i+1) for a,d in zip(u,v))
def avg(u):
    v=u.red(True)
    assert not v.d
    a=sum((C**b*S**i*X**h*r/(l+1) for (b,i,h,l,j,k),r in v.a.terms() if j==-v.j and k==-v.k and not l%2),R.constant(0))
    a,rem=divmod(a,(1-S*S)**2)
    assert not rem,rem
    r=[Q(0)]*3
    for (b,i,h,_,_,_),val in a.terms():
        for j,t in enumerate(integral(b,i+v.i+2,h)):r[j]+=val*t
    assert not r[2],r
    return r[:2]
def pair(u,v):
    return (tr(mm(bi,u),mm(bi,v))-tr(bi,u)*tr(bi,v)*Q(1,2)).red()
def detuning(h):
    a=ein([h],3,om2=1)[0][3]
    b=ein([h],3)[0][3]
    return plus(a,scale(b,-1))
def calc(name):
    (h,b,d),q=read(name)
    N=avg(pair(h,detuning(h)))[0]
    print('detuning',N)
    F,inv=ein([h,b,d],5,om2=q)
    assert all(not any(r.values()) for r in F[:4])
    m2=avg((ein([h],2)[0][2][0,0]-tr(bi,ein([h],2)[0][2])*Q(1,2))*Q(1,2))
    m4=avg((F[4][0,0]-tr(bi,F[4])*Q(1,2))*Q(1,2))
    print('M2,M4 / pi',m2,m4)
    t=tr(bi,h)
    u=pair(h,F[5])+pair(b,F[4])*2+pair(h,F[4])*t*Q(1,2)
    u+=tr(mm(inv[1],h),mm(bi,F[4]))*2-(tr(inv[1],h)*tr(bi,F[4])+t*tr(inv[1],F[4]))*Q(1,2)
    om4=[-v/N for v in avg(u)]
    print('omega2,omega4',q,om4)
    hat=[(v-q*z/m2[0])/(3*m2[0]**2) for v,z in zip(om4,m4)]
    print('hat2*pi,hat4*pi^2',q/(3*m2[0]),hat)
    return [q,m2[0],*om4,*m4,*hat]
if __name__=='__main__':
    data=calc(sys.argv[1])
    with open(sys.argv[1]+'.out','w') as f:print(*data,file=f)
