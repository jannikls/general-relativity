"""Argument principle via winding of factored continuants. Counterclockwise traversal."""
from core import *
maxN=3600
j=6
def settings(w):
    return w,C(4)+box(R('1e-6')),C(span(R(0),R('1e-8')))
def tile(X):
    w,A,a=X
    assert (w*a).abs_upper()<R('2e-8')
    # angular tail n>=1 use |R_n|<= 5e-8/n, |den|>=n^2+4n
    _,_,z,v,r,_=angular(*X)
    assert abs(z-5)+abs(v)+R('24')*R('5e-8')<1 and abs(r)<R('5e-8')
    assert abs(w*a)**2+6*abs(w*a)+R('5e-7')<R('1e-6')
    tail(radial(*X),maxN,cd=cfdata(*X))
def interior():
    for k in range(10):
        for l in range(44):
            w=C(span(R(8+4*k)/100,R(12+4*k)/100),span(-R(180-4*l)/100,-R(176-4*l)/100))
            tile(settings(w))
def chart(d,e):
    if d.real>e:return 0
    if d.imag>e:return 1
    if -d.real>e:return 2
    if -d.imag>e:return 3
    raise AssertionError
def step(w,N):
    X=settings(w)
    cd=cfdata(*X)
    D=radial(*X)
    m,e=tail(D,N,cd=cd)
    m,e=m.mid(),(m.rad()+e).upper()
    x,y,z,v,r,t=[(a.mid(),a.rad()) for a in cd]
    labels=[]
    for i in range(N,j,-1):
        a,b,g=i*(i+x[0])+y[0],i*z[0]+v[0],i*r[0]+t[0]
        da,db,dg=i*x[1]+y[1],i*z[1]+v[1],i*r[1]+t[1]
        d=b+a*(m-2)
        h=db+da*abs(m-2)+(abs(a)+da)*e
        if i>=24:assert d.real+h<0
        else:labels.append(chart(d,h))
        lo=abs(d)-h
        assert lo>0
        u=-(g-b+a)/d
        e=(u.rad()+(dg+abs(u-1)*db+abs(1+u*(m-2))*da+abs(u)*(abs(a)+da)*e)/lo).upper()
        m=u.mid()
    L=C(0)
    for i in range(j):
        a,b,c=abc(D,i)
        d=b+c*L
        labels.append(chart(d,0))
        L=-a/d
    a,b,c=abc(D,j)
    labels.append(chart(b+c*L+a*m,abs(a)*e))
    return labels
def edge(item):
    ctx.prec=128
    side,k=item
    corners=[C(8,-180),C(48,-180),C(48,-4),C(8,-4),C(8,-180)]
    def at(j):return (corners[side]*(32-j)+corners[side+1]*j)/3200
    def rec(x,y,d):
        assert d<22
        w=C(span(x.real,y.real),span(x.imag,y.imag))
        if abs(x-y)<R('.014'):
            try:
                return [step(w,1100 if w.real<R('.15') and w.imag<R('-.85') else 560)]
            except AssertionError:pass
        m=(x+y)/2
        return rec(x,m,d+1)+rec(m,y,d+1)
    return rec(at(k),at(k+1),0)
def count(pool):
    interior()
    seq=sum(pool.map(edge,[(i,k) for i in range(4) for k in range(32)],chunksize=1),[])
    turns=[]
    for col in zip(*seq):
        dif=[(b-a+1)%4-1 for a,b in zip(col,col[1:]+col[:1])]
        assert max(dif)<=1 and sum(dif)%4==0
        turns.append(sum(dif)//4)
    print("rectangle",len(seq),turns,"count",sum(turns),flush=True)
    assert sum(turns)==8
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(9) as pool:count(pool)
