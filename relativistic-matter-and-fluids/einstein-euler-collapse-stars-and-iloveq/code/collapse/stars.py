from balls import *
def stellar(d,c,n=70,validate=True,check=False):
    C=Jet(c,B(1),B(0))
    def f(x,y):
        U,V=Jet(*y[:3]),Jet(*y[3:])
        z=C*(1-x)
        a=z**(2*d-1)*(4*B.pi())
        g=C*(3*d-1)*z**(d-1)*(1-V*(2*x))/((1+z**d)*(V+a*z**d*U))
        return (2*U*g-U).flat()+((a*U-V)*g-V).flat()
    U=2*(3*d-1)*C**d/(1+C**d)/(4*B.pi()*C**(2*d-1)*(B(1)/3+C**d))
    V=C**(2*d-1)*U*(4*B.pi()/3)
    y=U.flat()+V.flat()
    x=B(0)
    while x<1:
        h=min(1-x, B(1)/64 if x==0 else x/4 if x<B(1)/4 else B(1)/16)
        if x>0 and x<B(1)/4:h=min(h,B(1)/4-x)
        if x+h<1 and x+h>B('0.999999'):h=1-x
        try:y,Y=step(f,x,h,y,n,[1,16,512,1,16,512],validate=validate)
        except Exception:
            print('failed',x.str(6),h.str(6));raise
        if check: nodes(d,c,x,h,Y)
        x+=h
    U,V=Jet(*y[:3]),Jet(*y[3:])
    R=U.v.sqrt()
    R=Jet(R,U.b/(2*R),U.c/(2*R)-U.b**2/(4*R**3))
    return (R*V).flat()+[R.v,R.b]
if __name__=='__main__':
    import time
    for d,s in enumerate(['0.4205288','0.44621351716'],1):
        c=B(s)
        for n in [24,42,78,100]:
            start=time.time()
            M,D,E,R,T=stellar(d,c,n,n==100)
            print(d,n, time.time()-start,'\n',c.str(80),M.str(70),D.str(10),E.str(8),R.str(70),T.str(8),flush=True)
            c=(c-D/E).mid()

def nodes(d,c,x,h,Y):
    # direct positive mass variation to x=3/4, negative density variation thereafter
    for j in range(32):
        t=B(2*j+1,1)/64
        X=x+h*t
        U,Up,_,V,Vp,_=[q.p(t)+B(0,q.e) for q in Y]
        z=c*(1-X)
        a=4*B.pi()*z**(2*d-1)
        assert U>0 and V>0 and 1-2*X*V>0
        if x<B(3)/4:
            assert Vp+(V-a*U)*Up/(2*U)>0,(X,Vp+(V-a*U)*Up/(2*U))
        else:
            g=c*(3*d-1)*z**(d-1)*(1-2*X*V)/((1+z**d)*(V+a*z**d*U))
            assert 2*U*g*(1-X)+c*X*Up<0,(X,Up)
centres=['0.42052880329982925663268569393750135443078028060329878396863222114',
         '0.44621351754785708087463778666540643673780260235900718876556638708841823']
def certify():
    for d,s in enumerate(centres,1):
        m=B(s).mid()
        X=m+B(0,'1e-57')
        n=136 if d==1 else 108
        M,D,E,R,T=stellar(d,X,n,True,True)
        M0,D0,_,R0,_=stellar(d,m,n)
        M=M0+(X-m)*D
        R=R0+(X-m)*T
        assert E<0 and T<0
        I=m-D0/E
        assert X.contains_interior(I.union(m)) and 0 in D
        print('TOV d',d,'Newton image',I.str(64),'Mcc',E.str(18),'Rc',T.str(18))
        for key,z in [('c',X),('rho_c',X**(2*d-1)),('M',M),('R',R)]:
            print(key,z.str(58),flush=True)
            assert z.rad()<B('1e-40')
        import cowling
        cowling.certify(d,X,M,R)
