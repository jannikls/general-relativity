"""Separate l<=2 coupled KN implementation for m=+-1.
Polynomialize the matrix ODE using a common denominator and roots of unity.
Use one Taylor recurrence, then extrapolate the slow branch to 1/r=0.
Truncated and recentered. This is a convergence test, not an enclosure."""
from flint import acb as C,arb as R,acb_mat as M,ctx
from math import comb
import sys

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

I=C(0,1)
def mid(X):return M(X.nrows(),X.ncols(),[C(z.real.mid(),z.imag.mid()) for z in X.entries()])
def stack(A,B):return M(A.nrows()+B.nrows(),A.ncols(),A.entries()+B.entries())
def rows(A,b,e):return M(e-b,A.ncols(),A.entries()[b*A.ncols():e*A.ncols()])
def run(alpha,delta,m,sigma,N,degree):
    require(abs(m)==1)
    d=R(delta);a=d*R(alpha);w=d*R(sigma);q2=1-a*a-d*d
    rp=1+d;rm=1-d;J=I*a;aw=a*w
    xi=(R(3)/20).sqrt()
    X=M([[R(-m)/2,xi],[xi,R(-m)/6]])
    X2=R(-m)/3
    L=M([[0],[2]]);S=X*L-X2*L
    Id=M([[1,0],[0,1]])
    E=M([[1,0,0],[0,1,0],[0,0,1]])
    A=M([[1,0,0,0,0,0]]);K=M([[0,1,0,0,0,0],[0,0,1,0,0,0]])
    B=M([[0,0,0,1,0,0],[0,0,0,0,1,0]])
    Z=M([[0,0,0,0,0,1]])
    def op(r):
        P=r*Id-J*X;T=r*Id+J*X
        h=r-J*X2;g=r+J*X2
        denom=(P.det()*T.det()*h*g)**2
        D=(r-rp)*(r-rm)
        P=P.inv();T=T.inv()
        sp=(aw*Id+3*J*P)
        U=L.transpose()-S.transpose()*sp
        V=L-(aw+3*J/h)*S
        H=2*(r-1+I*(w*(r*r+a*a)-a*m))
        # Eqs 11-14 in the ingoing phase convention
        AA=(3/h)*A+U*B+(6-4*q2/g-4*q2*r/(g*g))*Z
        KK=3*P*K-V*Z+2*P*(2*r*P-Id)*B
        BB=V*A+(6*Id-4*q2*T*(2*Id-r*T))*K+(H*Id-3*D*P)*B
        ZZ=(2*r/h-1)/h*A-U*K+(H-3*D/h)*Z
        return denom*D,denom*stack(D*stack(AA,KK),stack(BB,ZZ))
    # degree of common denominator 12, total degree <= 14
    roots=[(I*R.pi()*j/8).exp() for j in range(16)]
    data=[op(x) for x in roots]
    def lincomb(v):return sum(v,M(6,6))
    Ls=[sum(roots[(-j*k)%16]*data[j][0] for j in range(16))/16 for k in range(15)]
    Ms=[lincomb(roots[(-j*k)%16]*data[j][1] for j in range(16))*(C(1)/16) for k in range(15)]
    def translate(r):
        p=[r**j for j in range(15)]
        Lc=[sum(comb(j,k)*p[j-k]*Ls[j] for j in range(k,15)) for k in range(15)]
        Mc=[lincomb(comb(j,k)*p[j-k]*Ms[j] for j in range(k,15)) for k in range(15)]
        return Lc,Mc
    def step(y,r,h):
        Q,T=translate(r)
        hor=y is None
        if hor:
            require(Q[0].contains(0))
            y=stack(E,(-1/T[0][3,3])*M(3,3,[T[0][i,j] for i in range(3,6) for j in range(3)]))
        out=y
        terms=[y];hp=C(1)
        for k in range(1,N):
            rhs=M(6,3)
            for j in range(1,min(15-int(hor),k)+1):
                v=terms[-j]
                rhs+=T[j-1+int(hor)]*v
                if k!=j and j+int(hor)<15:rhs-=((k-j)*Q[j+int(hor)])*v
            if hor:
                u=(1/(k*Q[1]))*rows(rhs,0,3)
                low=rows(rhs+T[0]*stack(u,M(3,3)),3,6)
                nxt=stack(u,(1/(k*Q[1]-T[0][3,3]))*low)
            else:nxt=(1/(k*Q[0]))*rhs
            terms.append(nxt);hp*=h;out+=hp*nxt
        return mid(out)
    # interior, extract constant endpoint by shrinking distance to r_minus
    f=step(None,C(rp),C(-d/2));pos=C(1+d/2)
    for k in range(68):
        h=-min(pos.real-rm,rp-pos.real)*R('0.4')
        f=step(f,pos,C(h));pos+=h
    interior=rows(f,0,3)
    # Exterior complex ray. Interpolation nodes spaced uniformly in 1/Im(r).
    im=d/2;pos=C(rp,im);f=step(None,C(rp),I*im)
    samples=[]
    for j in range(degree+1):
        target=R(84)*degree/(w*(2*degree-j))
        while im<target:
            dy=min(im*R('0.33'),R(3)/w,target-im)
            if dy<R('1e-60'):break
            f=step(f,pos,I*dy);pos+=I*dy;im+=dy
        samples.append((1/pos,(1/pos**3)*rows(f,0,3)))
    slow=M(3,3)
    for j,(x,F) in enumerate(samples):
        c=C(1)
        for k,(b,_) in enumerate(samples):
            if k!=j:c*=b/(b-x)
        slow+=c*F
    amp=interior*mid(slow).inv()
    p=w-a*m/(rm*rm+a*a);q=w-a*m/(rp*rp+a*a)
    scale=w**3/(q*(rm*rm+a*a)*(d*d+(p*(rm*rm+a*a))**2))
    def local(c):
        Y=R(3).sqrt()*(1-m*c)/2;W=Y*(c+R(m)/2)/xi
        T=R(5).sqrt()*(1-m*c)*(1-c*c).sqrt()/2
        return sum(((abs(T*amp[0,i])/2)**2+q2*abs(Y*amp[1,i]+W*amp[2,i])**2)/(R(1)/4 if i==0 else q2) for i in range(3))*scale
    x=R(sigma)-m*R(alpha)
    result=[]
    for c in map(R,['1','0.6','0']):
        P2=(3*c*c-1)/2
        g=(4+x*x)*(1+P2/2)+(3*R(alpha)**2+R(sigma)**2)*(1-P2/2)-3*m*R(alpha)*x*P2
        law=4*d**8*R(sigma)**3*x*(1+x*x)*g/9
        ratio=(local(c)+local(-c))/(2*law)
        require(abs(ratio-1)<40*d,ratio)
        result.append(ratio.mid().str(15,radius=False))
    print(alpha,delta,m,sigma,N,degree,ctx.prec,*result,flush=True)
if __name__=='__main__':
    a,d,m,s,N,n,b=sys.argv[1:]
    ctx.prec=int(b);ctx.threads=1
    run(a,d,int(m),s,int(N),int(n))
