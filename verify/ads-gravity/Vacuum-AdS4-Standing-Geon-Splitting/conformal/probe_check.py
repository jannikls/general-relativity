if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Phase 2. Check both the standing variational columns using the sealed conformal engine.
X and iY are represented by P and P^6 with square-zero multiplication.
The only explicit pi^2 dependence is linear and at fourth order.
"""
import inspect
from pathlib import Path
from charges import *
root=Path('../standing')
def extract(u,k):
    assert not u.k
    if not u or u.a.degrees()[5]<k:return zero
    poly=u.a
    for _ in range(k):poly=poly.derivative(5)
    return L(poly.subs({'p':0})/fac(k),u.i,u.d,u.j)
def red(u,clean=False):
    v=original_red(u,clean)
    if v and v.a.degrees()[5]>1:
        v.a=v.a%(P**2)+extract(v,6).a*P**6
    return v
original_red=L.red
original_deriv=L.deriv
def deriv(u,n):
    if n==3:return (u-extract(u,0))*2
    return original_deriv(u,n)
def slow(u):
    return u.deriv(0)*Q(-3663,2240)+extract(u,1)*P**6*Q(21,16)
def compute(fields):
    # Apply the slow time derivative at both occurrences in ein.
    code=inspect.getsource(ein).replace('g[n-2][a,b].deriv(r)*om2','slow(g[n-2][a,b])').replace('gam[n-2][k,a,b].deriv(r)*om2','slow(gam[n-2][k,a,b])')
    assert code.count('slow(')==2
    namespace=dict(globals())
    exec(code,namespace)
    L.red=red
    L.deriv=deriv
    try:F=namespace['ein'](fields,5)[0]
    finally:L.red=original_red; L.deriv=original_deriv
    for n,h in enumerate(F[:5]):
        for key,u in h.items():assert not u,(n,key,len(u.a))
    return F[5]
def loadfile(filename,special):
    out={}
    with (root/filename).open() as f:
        for line in f:
            n,k,r,i,j,a,b,v,l=map(int,line.split())
            u=zero
            for _ in range(l):
                q,y,h,p,t=next(f).split()
                q,y,h,p=map(int,(q,y,h,p))
                assert (p==0 or (n in (4,5) and p==1)) and b+q+2>=0 and not v%2
                u+=L(C**(q+b+2)*X**h*Z**y*Q(t)*(special**p),a-h,-v//2)
            m=out.setdefault((n,k,r),mat())
            m[i,j]=m[j,i]=u.red(True)
    return out
def column(m,j):
    return {key:extract(v,[0,1,6][j]) for key,v in m.items()}
def project5(spec):
    H=loadfile('metric.dat',spec)
    fields=[mat() for _ in range(4)]
    for (n,k,r),m in H.items():
        for key,u in m.items():
            sign=(-1)**(key.count(0)+(r==2))
            fields[n-1][key]+=(u*L(1,j=k)+(u*L(sign,j=-k) if k else zero))*P**[0,1,6][r]
    F=compute(fields)
    print('pi^2 symbol =',spec,'full equations O(0..4) PASS')
    tests=loadfile('tests.dat',spec)
    results={}
    for col in range(3):
        v=column(F,col)
        m=H[1,1,int(col>0)]
        bar={key:u*(-1)**(key.count(0)+key.count(3)) for key,u in m.items()}
        for (k,l,r),test in [((1,2,int(col>0)),bar)]+list(tests.items()):
            if r!=int(col>0):continue
            val=avg(pair(v,test)*L(2,j=-k))
            results[col,k,l]=val
    return results
def audit():
    a,b=map(project5,[0,1])
    assert len(a)==54
    vals=[]
    for key in a:
        col,k,l=key
        assert b[key][1]==a[key][1],key
        v=[a[key][0],b[key][0]-a[key][0]+a[key][1]]
        if k==1:
            vals.append([u/(54 if col else Q(9,4)) for u in v])
        else:assert v==[0,0],(key,v)
    print('all 51 higher projections zero')
    W,Xr,Yr=vals
    for name,pair0 in zip(['omega4','X','Y','c4','b4'],vals+[[a-b for a,b in zip(W,Xr)],[a-b for a,b in zip(Yr,W)]]):
        print(name,pair0)
        row=next(row.split() for row in (root/'coefficients.tsv').read_text().splitlines() if row.startswith(name+'\t'))
        assert list(map(Q,row[1:]))==pair0
if __name__=='__main__':audit()
