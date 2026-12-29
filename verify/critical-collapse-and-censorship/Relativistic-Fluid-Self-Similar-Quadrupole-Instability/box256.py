import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Independent, scalar action in C,J coordinates. No native code or libgrproof imports."""
from flint import arb as A,ctx
from itertools import product
ctx.prec=256
ctx.threads=1
def hull(lo,hi):
    return A(lo).union(A(hi))
def split(lo,hi,n):
    for i in range(n):
        yield hull(((n-i)*lo+i*hi)/n,((n-i-1)*lo+(i+1)*hi)/n)
def action(a,X,u,s):
    q=X*u
    g=q+1
    d=hull(7,12)
    F=(1+q*a)/g
    H=(1+q*a)/(1-a)
    m=(2*F-g*d/(1-a))*u/(1-u)
    N=2*F+m
    n=N*u
    h=u*d
    L=1-a+m-q*N
    da=m-a*(L+q*a*N)
    # Differentiate m=u/(1-u)(2F-gd/(1-a)), allowing full independent density
    dlog=-2*q*a*(1+2*F)-(g+2*q*a)*m
    dm=(u*(2*q*da/g-g*d/(1-a)*(dlog+da/(1-a)))-2*L*m)/(1-u)
    dN=dm+2*q*da/g
    b=s*(1-a)
    w=q*a*N-1
    v=L+a*(q*N-1)
    f=b*(b+v)-s*da
    mp=dm+(L+w)*m-q*(dN+a*(q*N-1)*N)
    W=2*h*H-a*a
    Z=1+X*W
    E=-2*(2*q*N*n+2*h*(1-3*H)-2*a*(m-a))
    T=6*u*Z+2*q*(a*(2*m+a)-2*h)-2*W
    r=4*a+q*(m+2*a)
    def rhs(K,B,C,J,P):
        M=J-C
        V=K+X*C
        lt=B+b*K
        lc=M+b*C
        p=-2*n*V-M-(b+2*m)*P
        acoustic=(r*lt+f*K+T*V+(2*b+v-u*(N+2+w))*B+
                  g*(X*a*lc-2*Z*C)-(1-q)*M+
                  2*((g*a*(1+q*N)-m*(1-q))*P+q*a*p))
        wave=(E*V+4*(m-a)*lt+4*Z*C+X*(3*m*lc+f*C+(2*b+v)*M)
              +(2-5*q*N-w)*M-2*(2*q*N*m-2*(m-a)+mp)*P-2*(m-a)*p)
        t=1-X
        return t*(B+2*L*K),t*(2*L*B-acoustic/(1-u)),t*M,wave+t*M,t*(p+L*P)
    return list(zip(*(rhs(*(int(i==j) for i in range(5))) for j in range(5))))
def certify(near):
    lo=A('-.4' if near else '-.056')
    widths=list(map(A,['.28','.5','.25','1','.30'] if near else ['.65','.79','.30','1','.50']))
    ranges=[hull(-h,h) for h in widths]
    if near:ranges[2]=hull(0,widths[2])
    ranges[3]=A(1)
    margins={}
    def bound(key,val):
        if not val>0: raise ValueError((key,val,coords))
        if key not in margins or val.lower()<margins[key]:margins[key]=val.lower()
    def form(row,vec):return sum(a*b for a,b in zip(row,vec))
    cells=0
    for coords in product(split(lo,A(0),20),split(A('.48') if near else A(0),A(1),20),
                          split(A(0),A(1)/(70 if near else 4096),5),split(A('.341'),A('.420'),5)):
        cells+=1
        R=action(*coords)
        bound('growth',form(R[3],ranges))
        for i in (0,1,2,4):
            for sign in (-1,1):
                key='KBCJP'[i]+('+' if sign==1 else '-')
                vec=ranges.copy()
                if near and i==2 and sign==-1:
                    # At C=0, J=1 the row t*(J-C) divides by t on the open tail.
                    assert R[2][3].contains(1-coords[1])
                    assert all(R[2][j].is_zero() for j in (0,1,4))
                    bound(key+'/(1-xi)',A(1))
                    continue
                vec[i]=face=sign*widths[i]
                bound(key,-sign*form([c-face*d for c,d in zip(R[i],R[3])],vec))
    print('near' if near else 'far',cells,'cells',ctx.prec,'bits')
    for key,v in margins.items():
        w=int((v*10**10).lower().floor().unique_fmpz())
        assert w>0 and v>=A(w)/10**10
        print(key,'>=',w,'e-10')
if __name__=='__main__':
    for near in (False,True):certify(near)
