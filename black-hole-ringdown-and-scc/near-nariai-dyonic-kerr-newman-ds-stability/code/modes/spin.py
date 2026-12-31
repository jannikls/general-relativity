"""Exact polynomial-ring checks of the Pauli system and charge-unit flux form."""
from pathlib import Path

def require(*conditions):
    if not all(conditions):
        raise ArithmeticError("failed polynomial identity")

def paths():
    """Derive (4) and the upper triangular residue gauge from (1)."""
    import sympy as S
    d,t,r,R,P,p2,K,Kp,O,m,sig,s,q,k,B,PR,Q,nu,U,T,l,H = S.symbols(
        "delta t r R P p2 K Kp Omega m sigma s q k B PR Q nu U T lambda H")
    I=S.I
    # B=a^2+e, PR=P(R), p2=t(1-t), H=sqrt(p2 K). Work per unit dt.
    Y=O*(B+PR)
    h=t-S.Rational(1,2)
    a=B+PR+d*h*(r+R)
    w=O*m+d*sig
    Z=B*w-Y*m
    D=d**2*p2*K
    Dr=d*((1-2*t)*K+d*p2*Kp)
    A3=d*((3*Dr/4+I*s*(a*w-Y*m))/D-3*r/P+2*I*s*q*Z/(k*P))
    A1=d*(I*T+2*s*Q*nu*Z/(k*P))/(d*H)
    A2=d*(U+l)/(d*H)
    C=3*(1-2*t)/(4*p2)+d*(3*Kp/(4*K)-3*r/P)
    f=O*(h*(r+R)/(p2*K)-2*q*PR*d/(k*P))
    G=2*Q*nu*B*d/(k*P*H)
    F0=a/(p2*K)+2*q*B*d**2/(k*P)
    g=-2*Q*nu*O*PR/(k*P*H)
    require(S.cancel(A3-C-I*s*(F0*sig+f*m))==0,
            S.cancel(A1-I*T/H-s*(G*sig+g*m))==0)
    b=2*Q*nu/(k*P)
    diagonal=Dr/(2*d*p2*K)+I*s*(a*sig+m*O*h*(r+R))/(p2*K)-3*r*d/P+2*I*s*q*d*Z/(k*P)
    require(S.cancel(A3-Dr/(4*d*p2*K)-diagonal)==0,
            S.cancel(-I*H*(A1-I*A2)-(T-l-U-I*s*b*Z))==0,
            S.cancel(I*H*(A1+I*A2)-(-T-l-U+I*s*b*Z))==0)
    x,y,z,j,n,o=S.symbols("x y z j n o",real=True)
    X,Y,Z=S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-I],[I,0]]),S.diag(1,-1)
    mat=(x+I*j)*X+(y+I*n)*Y+(z+I*o)*Z
    require((Z*mat+mat.H*Z-2*(z*S.eye(2)-j*Y+n*X)).expand()==S.zeros(2),
            (Y*mat+mat.H*Y-2*(y*S.eye(2)-o*X+j*Z)).expand()==S.zeros(2))
    print("PASS scaled contours, horizon residue gauge and two current identities")

def polynomial():
    import sympy as S
    from sympy.polys.rings import ring
    R,r,E,u,v,w,z,l = ring("r,E,u,v,w,z,l",S.QQ)
    src = Path(__file__).resolve().parent/"intertwiner.tsv"
    data = src.read_bytes()
    T = [R.zero for _ in range(4)]
    require(len(data.splitlines()) == 1154)
    for line in data.decode().splitlines()[1:]:
        i,*exps,c = line.split()
        require(0<=int(i)<4,len(exps)==7,min(map(int,exps))>=0,int(exps[0])<=4)
        T[int(i)] += R.from_dict({tuple(map(int,exps)):S.QQ.convert(S.Rational(c))})
    def bar(a):
        return R.from_dict({k:(-1)**(k[4]+k[5])*b for k,b in a.items()})
    require(bar(T[0])==T[3],bar(T[1])==-T[1],bar(T[2])==-T[2])
    P = r*r-E
    nu,L,t = v*r-1,E*(1+u),1+u-v*v
    D = (r*r+E*u)*(L-t*r*r)+L*(1-2*v*r)
    d = D.diff(r)
    K = (L*w+t*z)*P+(u*L+E*t)*z
    # Rebuild the gauge from the upper triangular residue system in the text.
    def mul(X,Y):
        a,b,c,d = X
        A,B,C,D = Y
        return (a*A+b*C,a*B+b*D,c*A+d*C,c*B+d*D)
    def gauge(s):
        f = l*P+v*E-r
        g = 3*(v*(r*r+E)-2*r)/2-2*s*z*nu
        C = L*((d/2+s*K)*P-3*r*D+2*s*z*D)
        raw = (C,L**2*(g-f),-L*D*(g+f),-C)
        B = (R.one,R.zero,nu,P)
        a = (L*(1+u)+E*(u-1)*v*v/2)*r-L*v/2-L*l*nu+s*(L*P*w-(L*u+t*r*r)*z)
        b = L*((E*v+3*r*r*v-4*r)/2-l*P-2*s*z*nu)
        c = (-3*u*v*L+t*v*r*r-4*t*r)/2+l*(L*u+t*r*r)-2*s*L*nu*w
        A = (a,b,c,-a)
        for x,y,m in zip(mul(raw,B),mul(B,A),B):
            require(x==L*P*(y+D*m.diff(r))-L*r*D*m)
        return A
    plus,minus=gauge(1),gauge(-1)
    for x,y,m in zip(mul(T,plus),mul(minus,T),T):
        require(D*m.diff(r)-d*m+x==y)
    adj=T[3],-T[1],-T[2],T[0]
    for x,y,m in zip(mul(adj,minus),mul(plus,adj),adj):
        require(D*m.diff(r)-d*m+x==y)
    det=T[0]*T[3]-T[1]*T[2]
    require(D*det.diff(r)==2*d*det)
    H=P*nu*(T[0]-T[3])+P**2*T[2]-nu**2*T[1]
    quotient,rem=(8*L*H-P*K*(d**2-4*K**2)).div(D)
    require(rem==0,len(quotient)==204)
    print("PASS charge gauge, spin map, Hermiticity, conserved determinant, horizon flux mod D*")


if __name__=="__main__":
    paths()
    polynomial()
