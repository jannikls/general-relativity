"""Turn validated analytic disk data into D, x^2 P and radial enclosures."""
import sys
if not __debug__: raise RuntimeError('optimization')
sys.path.insert(0,'fluid')
import balls
from balls import B,ctx,P,Tail,norm
ctx.prec=420
def read(name):
    with open('.tmp/'+name+'.raw') as f:
        for header in f:
            a,h,e=map(B,header.split(';'))
            assert a.is_exact() and h.is_exact() and e<B('1e-48'),header
            N=balls.N=215 if name=='he' else 141
            ctx.cap=N+1
            X=Tail(P([a,h*33/32]))
            def model():
                p=P(list(map(B,next(f).split(';'))))
                assert p.length()<=N+1
                p[N]+=B(0,e.upper())
                return Tail(p,e.upper())
            if name=='he':
                A,b=model(),model()
                w=Tail(0)
            else:
                z,v,u=model(),model(),model()
                b=1/z; w=X*X*u
                A=1+2*w*(1+(X*v)**2/3+4*v/(3*z))/(1-(X*v)**2)
                for j in range(32):
                    t=B(2*j+1,1)/66
                    x=a+h*33/32*t
                    Z,V,U=[p.p(t)+B(0,p.e) for p in (z,v,u)]
                    assert U>0 and Z>0 and abs(x*V)<1 and Z+V>0
                    # acoustic regularity near the sonic patch is checked by its Taylor division
                    if a!=1:
                        diff=x*(Z+V)-(1+Z*V*x*x)/B(3).sqrt()
                        assert (diff>0 if a>1 else diff<0)
            D=(b-X*X/b)/2
            p=A*b/2
            q=-3*p+3*b/2+b*w/3
            for j in range(16):
                t=B(2*j+1,1)/33
                assert A.p(t)>A.e and b.p(t)>b.e
            yield a,h,[D,p,q]
def write(name):
    with open('.tmp/'+name+'.dat','w') as f:
        for a,h,models in read(name):
            print(a.str(150),h.str(150),file=f)
            for m in models:
                assert m.e<B('1e-44'),(a,m.e)
                n=100
                print((m.e+norm(m.p.right_shift(n))).upper().str(12),file=f)
                for i in range(n):print(m.p[i].str(30),file=f)
if __name__=='__main__':
    for name in sys.argv[1:]:write(name)
