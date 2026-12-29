if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
from fourth import *
from flint import fmpq_series as series
def verify():
    data=json.load(open('fourth.json'))
    for key,rows in data.items():
        l,n=map(int,key.split(','))
        for infinity in (False,True):
            # x=asin(s) or pi/2-asin(c), interpolate as polynomial in pi/2
            for half in ([0,1,2] if infinity else [0]):
                ctx.cap=64
                y=series([0,1])
                a=(1-y*y).sqrt()
                c,s,x=(y,a,half-y.asin()) if infinity else (a,y,y.asin())
                def row(u):
                    return sum((c**b*s**(i+20)*x**h*Q(v) for b,i,h,v in u),series([0]))
                r,j,k,t,u,v=map(row,rows)
                def val(f):
                    return next((i for i in range(50) if f[i]),60)- (0 if infinity else 20)
                if not l:
                    if half==0:print(key,infinity,'mono',val(r),val(j))
                    continue
                L=Q(l*(l+1),2)
                # multiply whole expressions by s^4 c^6 to clear poles
                # instead use exact Laurent series by explicit division
                def div(f,g):
                    if g[0]:return f/g
                    assert not f[0],(key,infinity)
                    return series(f.coeffs()[1:])/series(g.coeffs()[1:])
                U=-div(div(u,c),c)/L
                T=2*div(div(v,c),c)
                if n:
                    V=div(div(k,c),c)/n
                    A=div(div(s*s*r+s*c*U+s**3*c*V,c),c)/(L-1)
                    B=T-A
                    d=div(div(B,s),c)+V
                    h=n*B+div(div(t,c),c)/L
                    # (D,H) = M(Phi,Phi')
                    p=div(div(s*c*d-h/n,c),c)/(L-1)
                    z=d-L*c*div(p,s)
                else:
                    d=div(div(T-r-div(c*U,s),s),c)
                    b=div(div((1+s*s)*T,s),c)+U-d
                    # (A,D) = M(Phi,Phi')
                    z=div(div(b+d,s),s)
                    p=div(s*(d-z),c)/L
                if infinity:
                    assert val(p)>=0 and val(z)>=1 and val(T)>=2 and (not n or val(A)>=2)
                else:
                    assert val(p)>=l-2 and val(z)>=l-3 and val(T)>=l
                    assert not n or val(A)>=l
                    force=c*p.derivative()-20*div(c*p,s)+z
                    k=l-1
                    P0=force[k-2+20]/(k*(k-1)-2*L)
                    assert force[k+20]==(n*n-k*k)*P0,(key,P0,force[k+20])
                    assert (k+L)*P0==p[k-1+20],key
                    if n:assert P0==0
                    assert T[l+20] == k*P0-p[k-1+20]+(A[l+20] if n else 0),key
                if half==0:print(key,'boundary' if infinity else 'center',val(p),val(z),val(T))
if __name__=='__main__':verify()
